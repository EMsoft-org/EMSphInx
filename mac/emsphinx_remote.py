#!/usr/bin/env python3
# EMSphInx Remote: a small Mac app to run EMSphInx indexing on an HPC cluster (e.g. WSU Kamiak) without the terminal.
#
# It runs a local web server (127.0.0.1 only, protected by a random token) and opens its window in the browser.
# Everything on the cluster is done with the Mac's own ssh / scp, through one shared connection that you log in
# to once (in a Terminal window, so Okta / opkssh / passwords / two factor prompts all work as usual).
#
# Only the Python 3 standard library is used. Run directly:  python3 emsphinx_remote.py
# or build a double-clickable app with:                     ./make_app.sh
#
# For testing without a cluster, set the host to "local": commands then run on this computer
# (sbatch / squeue / sacct must exist, e.g. real Slurm or test stubs).

import argparse
import datetime
import hashlib
import json
import math
import os
import re
import secrets
import shlex
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
import traceback
import urllib.error
import urllib.parse
import urllib.request
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

WINDOWS = sys.platform == "win32"

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import preview  # noqa: E402  (local previews: IPF map and processed patterns)
import jpgscan  # noqa: E402  (scans stored as one image per pattern)

if WINDOWS:
	# started with pythonw.exe there is no console: keep every ssh / scp call from flashing a console window
	_NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
	_Popen_init = subprocess.Popen.__init__

	def _popen_no_window(self, *a, **kw):
		if not kw.get("creationflags"):
			kw["creationflags"] = _NO_WINDOW
		_Popen_init(self, *a, **kw)
	subprocess.Popen.__init__ = _popen_no_window

APP_NAME = "EMSphInx Remote"
VERSION = "1.0"

DEFAULTS = {
	"host": "kamiak.wsu.edu",
	"user": "",
	"src": "~/EMSphInx",                    # EMSphInx checkout on the cluster
	"build": "~/EMSphInx/build-cuda",       # build directory on the cluster
	"workdir": "~/emsphinx-scans",          # results, logs and namelists (one folder per job)
	"scratch": "auto",                      # uploads: "auto" = a Kamiak scratch workspace (mkworkspace), a folder, or "none" (= workdir)
	"modules": "gcc/11.5 cuda/12.2.0 hdf5/1.10.2",
	"gpu_partition": "camas",
	"cpu_partition": "kamiak",
	"account": "",
	"download_dir": "~/Downloads/EMSphInx",
	"opk_provider": "kamiak",               # opkssh provider alias ("opkssh login kamiak"), empty to log in with plain ssh
	"opkssh_path": "",                      # full path of the opkssh program, empty = search for it
	"upload_streams": "4",                  # parallel ssh connections for large uploads (1 = one stream)
	"precision": "double",                  # default for new jobs: "double", or "mixed" (fast mode, --gpu-float)
}


def config_dir():
	if sys.platform == "darwin":
		d = os.path.expanduser("~/Library/Application Support/" + APP_NAME)
	elif WINDOWS:
		d = os.path.join(os.environ.get("APPDATA") or os.path.expanduser("~"), APP_NAME)
	else:
		d = os.path.expanduser("~/.config/emsphinx-remote")
	os.makedirs(d, exist_ok=True)
	return d


def load_json(name, default):
	try:
		with open(os.path.join(config_dir(), name)) as f:
			return json.load(f)
	except (OSError, ValueError):
		return default


def save_json(name, data):
	p = os.path.join(config_dir(), name)
	tmp = p + ".tmp"
	with open(tmp, "w") as f:
		json.dump(data, f, indent=1)
	os.replace(tmp, p)


CONFIG = dict(DEFAULTS, **load_json("config.json", {}))
CONFIG_LOCK = threading.Lock()
JOBS = load_json("jobs.json", [])  # jobs submitted from this app (newest first)
JOBS_LOCK = threading.Lock()


def save_jobs():
	with JOBS_LOCK:
		save_json("jobs.json", JOBS)


################################################################################
#                                 file headers                                 #
################################################################################

def read_ang_header(path):
	"""Scan information from a TSL/EDAX .ang header."""
	info = {}
	keys = {
		"x-star": "xstar", "y-star": "ystar", "z-star": "zstar",
		"xstep": "xstep", "ystep": "ystep", "ncols_odd": "cols", "ncols_even": "cols_even", "nrows": "rows", "grid": "grid",
		"workingdistance": "wd",
	}
	with open(path, "r", errors="replace") as f:
		for line in f:
			if not line.startswith("#"):
				break
			parts = line[1:].replace(":", " ").split()
			if len(parts) < 2:
				continue
			k = parts[0].lower()
			if k in keys:
				info[keys[k]] = parts[1]
			elif "elevation" in k:  # camera elevation angle (newer files)
				info["thetac"] = parts[-1]
			elif k in ("sampletiltangle", "sampletilt"):
				info["sampletilt"] = parts[-1]
	for k in ("xstar", "ystar", "zstar", "xstep", "ystep", "thetac", "wd", "sampletilt"):
		if k in info:
			try:
				info[k] = float(info[k])
			except ValueError:
				del info[k]
	for k in ("cols", "cols_even", "rows"):
		if k in info:
			try:
				info[k] = int(float(info[k]))
			except ValueError:
				del info[k]
	return info


def read_pattern_header(path):
	"""Pattern size / count from an EDAX .up1/.up2 file (other formats: size unknown here)."""
	if os.path.isdir(path):
		return jpgscan.folder_info(path)
	ext = os.path.splitext(path)[1].lower()
	info = {"format": ext[1:]}
	size = os.path.getsize(path)
	if ext in (".up1", ".up2"):
		with open(path, "rb") as f:
			hdr = f.read(16)
		if len(hdr) == 16:
			ver, w, h, off = struct.unpack("<4i", hdr)
			if 0 < w < 100000 and 0 < h < 100000 and 0 < off < size:
				bpp = 1 if ext == ".up1" else 2
				info.update({"width": w, "height": h, "count": (size - off) // (w * h * bpp)})
	info["bytes"] = size
	return info


################################################################################
#                                    remote                                    #
################################################################################

class RemoteError(RuntimeError):
	pass


def control_path():
	# short path: unix sockets are limited to ~100 characters
	return os.path.join(tempfile.gettempdir() if sys.platform != "darwin" else "/tmp", "emsphinx-remote-%C")


def target():
	h = CONFIG["host"].strip()
	u = CONFIG["user"].strip().split("@")[0]  # "first.last@wsu.edu" -> "first.last"
	return (u + "@" + h) if u else h


def is_local():
	return CONFIG["host"].strip() == "local"


def ssh_base(batch=True):
	# Windows OpenSSH has no connection sharing (ControlMaster): every command opens its own connection,
	# which works without prompts once "opkssh login" has stored its key
	opts = [] if WINDOWS else ["-o", "ControlMaster=auto", "-o", "ControlPath=" + control_path(), "-o", "ControlPersist=12h"]
	opts += ["-o", "ServerAliveInterval=15", "-o", "ServerAliveCountMax=3", "-o", "ConnectTimeout=15"]
	if batch:
		opts += ["-o", "BatchMode=yes"]
	return opts


def drop_connection():
	"""Close the shared ssh connection; the next command opens a new one."""
	if is_local() or WINDOWS:
		return
	try:
		subprocess.run(["ssh"] + ssh_base() + ["-O", "exit", target()], capture_output=True, timeout=5)
	except subprocess.TimeoutExpired:
		pass


WAKE = {"offset": time.time() - time.monotonic(), "lock": threading.Lock()}


def check_wake():
	"""After the Mac slept, the shared connection is usually dead without ssh knowing: drop it.

	time.monotonic() stops while a Mac (or Windows PC) sleeps and time.time() doesn't, so their difference jumps."""
	with WAKE["lock"]:
		off = time.time() - time.monotonic()
		slept = off - WAKE["offset"]
		WAKE["offset"] = off
	if slept > 30:
		print("woke up after %.0f s asleep: reconnecting" % slept, flush=True)
		drop_connection()


def connection_lost(rc, msg):
	"""ssh failed for network reasons (not authentication): worth one retry on a fresh connection."""
	if rc != 255:
		return False
	return not any(k in msg for k in ("Permission denied", "Host key verification", "Could not resolve"))


def refused(code, err):
	"""ssh failed while setting up the connection (sshd throttling bursts of new connections)."""
	return code == 255 and ("kex_exchange_identification" in err or "Connection reset by" in err
							 or ("Connection closed by" in err and "port" in err and "Permission denied" not in err))


def run_remote(cmd, timeout=120, check=True, retry=True):
	"""Run a bash command on the cluster (login shell, so modules / Slurm are on the PATH).

	retry: run it again once on a fresh connection if the connection broke (not for sbatch)."""
	check_wake()
	if is_local():
		args = ["bash", "-lc", cmd]
	else:
		args = ["ssh"] + ssh_base() + [target(), "bash -lc " + shlex.quote(cmd)]
	for wait in (5, 15, 30, 60, 0):
		try:
			p = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
		except subprocess.TimeoutExpired:
			raise RemoteError("timed out after %d s: %s" % (timeout, cmd[:80]))
		# the login node refused the connection before logging in (too many new connections in a short
		# time): nothing ran, so wait and connect again; safe for every command, sbatch too
		if not wait or is_local() or not refused(p.returncode, p.stderr):
			break
		time.sleep(wait)
	if retry and not is_local() and connection_lost(p.returncode, p.stderr):
		drop_connection()
		return run_remote(cmd, timeout, check, retry=False)
	if check and p.returncode != 0:
		msg = (p.stderr.strip() or p.stdout.strip() or "exit code %d" % p.returncode)
		if p.returncode == 255 and not is_local():
			if "Permission denied" in msg:
				user = CONFIG.get("user", "").strip()
				msg = ("%s refused the login for user '%s'. %s\n%s" % (CONFIG["host"], user or os.environ.get("USER") or os.environ.get("USERNAME", "?"),
					"Is that your cluster user name? Enter it in User name on the Connection tab, Save settings, then Log in again."
					if not user else "Check the user name on the Connection tab, then Log in again (an expired Okta login also causes this).", msg))
			else:
				msg = "not connected to %s (click Log in on the Connection tab)\n%s" % (CONFIG["host"], msg)
		raise RemoteError(msg)
	return p.stdout


def rpath(p):
	"""Remote path for use inside a remote shell command ('~/x' -> "$HOME"/'x')."""
	p = p.strip()
	if p == "~":
		return '"$HOME"'
	if p.startswith("~/"):
		return '"$HOME"/' + shlex.quote(p[2:])
	return shlex.quote(p)


def scp_path(p):
	"""Remote path for scp (relative paths are relative to the home folder)."""
	p = p.strip()
	if p.startswith("~/"):
		return p[2:]
	return p


def remote_home():
	if not getattr(remote_home, "cache", None):
		remote_home.cache = run_remote('echo "$HOME"').strip()
	return remote_home.cache


def abs_remote(p):
	p = p.strip()
	if p.startswith("~/"):
		return remote_home().rstrip("/") + "/" + p[2:]
	if p == "~":
		return remote_home()
	return p


def remote_name(local):
	"""Name a local file gets on the cluster: spaces and odd characters become _ (safe for scp and namelists)."""
	return re.sub(r"[^A-Za-z0-9_.+-]+", "_", os.path.basename(local))


def busy_dirs():
	"""Working folders of your queued and running jobs."""
	out = run_remote("squeue -h -u \"$USER\" -t PENDING,RUNNING,CONFIGURING -o %Z 2>/dev/null", check=False)
	return {l.strip().rstrip("/") for l in out.splitlines() if l.strip()}


def fmt_bytes(n):
	return "%.1f GB" % (n / 1e9) if n >= 1e9 else "%.0f MB" % (n / 1e6)


def upload(local, remote_dir, log=None, move_from=()):
	"""Copy a local file into a remote folder.

	The file is streamed through the shared ssh connection, so progress can be shown, and an
	interrupted upload resumes where it stopped (when the start of the remote file matches)."""
	name = remote_name(local)
	size = os.path.getsize(local)
	dest = remote_dir.rstrip("/") + "/" + name
	q = rpath(dest)
	have = run_remote("stat -c %%s %s 2>/dev/null || echo -1" % q).strip()
	have = int(have) if have.lstrip("-").isdigit() else -1
	if have == size:
		return "already uploaded"
	for d, how in move_from:  # already on the cluster elsewhere (e.g. uploaded to the home folder before)
		other = d.rstrip("/") + "/" + name
		if other == dest:
			continue
		if run_remote("stat -c %%s %s 2>/dev/null || echo -1" % rpath(other)).strip() == str(size):
			if how == "mv" and d.rstrip("/") in busy_dirs():
				how = "cp"  # a queued or running job still reads it there
			if log:
				log("%s: already on the cluster in %s, %s it (no upload)" % (name, d, "moving" if how == "mv" else "copying"))
			run_remote("%s %s %s" % ("mv -f" if how == "mv" else "cp -p", rpath(other), q), timeout=7200)
			return "moved on the cluster" if how == "mv" else "copied on the cluster"
	if is_local():
		shutil.copyfile(local, os.path.expanduser(dest))
		return "uploaded"

	try:
		streams = max(1, min(16, int(CONFIG.get("upload_streams") or 1)))
	except ValueError:
		streams = 1
	if streams > 1 and size >= PARALLEL_MIN and have <= 0:
		awake = set_windows_awake(True)
		try:
			return parallel_upload(local, name, size, dest, streams, log)
		except ParallelUnavailable as e:
			if log:
				log("%s: parallel upload not possible (%s), using one stream" % (name, e))
		finally:
			if awake:
				set_windows_awake(False)

	start = 0
	if 0 < have < size:  # resume only if the part already there is the start of this file
		n = min(have, 1 << 20)
		with open(local, "rb") as f:
			mine = hashlib.md5(f.read(n)).hexdigest()
		theirs = run_remote("head -c %d %s | md5sum" % (n, q)).split()[0]
		if mine == theirs:
			start = have
			if log:
				log("%s: resuming at %s of %s" % (name, fmt_bytes(start), fmt_bytes(size)))

	awake = None
	if sys.platform == "darwin" and shutil.which("caffeinate"):  # keep the Mac from sleeping mid-upload
		awake = subprocess.Popen(["caffeinate", "-i"])
	win_awake = set_windows_awake(True)
	try:
		return stream_upload(local, name, size, q, start, log)
	finally:
		if awake:
			awake.terminate()
		if win_awake:
			set_windows_awake(False)


PARALLEL_MIN = 256 << 20   # files at least this large are uploaded over several connections
UPLOAD_BLOCK = 4 << 20     # part boundaries and dd block size
# fast ciphers first (AES-GCM uses the CPU's AES instructions), then whatever the server prefers
FAST_CIPHERS = ["-o", "Ciphers=aes128-gcm@openssh.com,aes256-gcm@openssh.com,chacha20-poly1305@openssh.com,aes128-ctr,aes256-ctr",
				"-o", "Compression=no"]


class ParallelUnavailable(RuntimeError):
	pass


def ssh_direct():
	"""ssh options for an extra, independent connection (not the shared one: parallel streams need their own TCP connections)."""
	opts = ["-o", "ControlPath=none", "-o", "ControlMaster=no"] if not WINDOWS else []
	return opts + ["-o", "ServerAliveInterval=15", "-o", "ServerAliveCountMax=3", "-o", "ConnectTimeout=15", "-o", "BatchMode=yes"] + FAST_CIPHERS


def parallel_upload(local, name, size, dest, streams, log):
	"""Upload a large file over several ssh connections at once, each writing its own range of the file with dd.

	The data goes to dest.part, renamed when complete; the ranges done so far are kept in uploads.json, so a
	stopped upload resumes (each range restarts a little before where it stopped)."""
	part = dest + ".part"
	q = rpath(part)
	st = os.stat(local)
	key = "%s|%s|%d|%d" % (CONFIG["host"], dest, size, int(st.st_mtime))
	state = load_json("uploads.json", {})
	ranges = state.get(key)
	exists = run_remote("test -f %s && echo yes || echo no" % q).strip() == "yes"
	if not ranges or not exists:
		per = int(math.ceil(size / float(streams) / UPLOAD_BLOCK)) * UPLOAD_BLOCK
		ranges = [[a, min(size, a + per), a] for a in range(0, size, per)]  # [start, end, done up to]
		run_remote("rm -f %s && touch %s" % (q, q))
	elif log:
		log("%s: resuming (%s of %s already there)" % (name, fmt_bytes(sum(d - a for a, e, d in ranges)), fmt_bytes(size)))
	# one test connection first: without key based login (e.g. a password typed in a console) this fails at once
	for wait in (5, 15, 30, 0):
		t = subprocess.run(["ssh"] + ssh_direct() + [target(), "true"], capture_output=True, timeout=60)
		if not wait or not refused(t.returncode, t.stderr.decode(errors="replace")):
			break
		time.sleep(wait)
	if t.returncode != 0:
		raise ParallelUnavailable("an extra ssh connection needs a login: " + (t.stderr.decode(errors="replace").strip().splitlines() or ["?"])[-1])
	lock = threading.Lock()
	errors = []
	sent = [d - a for a, e, d in ranges]
	base = sum(sent)

	def save():
		with lock:
			s2 = load_json("uploads.json", {})
			s2[key] = ranges
			save_json("uploads.json", s2)

	def stream(k, log_retry):
		"""Send range k from where it got to; True when the range is complete."""
		a, e, d = ranges[k]
		start = max(a, (d - (32 << 20)) // UPLOAD_BLOCK * UPLOAD_BLOCK)  # redo the last bit: it may not have reached the disk
		if start >= e:
			return True
		with lock:
			sent[k] = start - a
		errf = tempfile.TemporaryFile()
		cmd = "dd of=%s bs=%d seek=%d conv=notrunc iflag=fullblock status=none" % (q, UPLOAD_BLOCK, start // UPLOAD_BLOCK)
		proc = subprocess.Popen(["ssh"] + ssh_direct() + [target(), cmd], stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=errf)
		pos, last_save = start, time.time()
		try:
			with open(local, "rb") as f:
				f.seek(start)
				while pos < e and not errors:
					buf = f.read(min(UPLOAD_BLOCK, e - pos))
					if not buf:
						break
					proc.stdin.write(buf)
					pos += len(buf)
					with lock:
						sent[k] = pos - a
					if time.time() - last_save > 10:
						ranges[k][2] = max(a, pos - (32 << 20))
						save()
						last_save = time.time()
			proc.stdin.close()
		except (BrokenPipeError, OSError):
			pass
		rc = proc.wait()
		errf.seek(0)
		err = errf.read().decode(errors="replace").strip()
		if rc == 0 and pos >= e:
			ranges[k][2] = e
			save()
			return True
		ranges[k][2] = max(ranges[k][2], max(a, pos - (32 << 20)))
		save()
		log_retry(k, err.splitlines()[-1] if err else "connection lost")
		return False

	def worker(k):
		time.sleep(3 * k)  # stagger: a burst of new connections makes the login node reset them
		for attempt in range(8):
			if errors:
				return
			if stream(k, lambda k, msg: log and log("%s: connection %d dropped (%s), retrying in %d s" % (name, k + 1, msg[:120], 10 * (attempt + 1)))):
				return
			time.sleep(10 * (attempt + 1))
		with lock:
			errors.append("connection %d kept dropping" % (k + 1))

	if log:
		log("%s: uploading over %d connections" % (name, len(ranges)))
	threads = [threading.Thread(target=worker, args=(k,), daemon=True) for k in range(len(ranges))]
	t0 = time.time()
	for th in threads:
		th.start()
	while any(th.is_alive() for th in threads):
		time.sleep(2)
		check_wake()
		with lock:
			done = sum(sent)
		rate = (done - base) / max(time.time() - t0, 1e-3)
		left = (size - done) / rate if rate > 0 else 0
		if log:
			log("%s: %s of %s (%d%%), %.1f MB/s, about %s left" % (
				name, fmt_bytes(done), fmt_bytes(size), 100 * done // size, rate / 1e6,
				"%d min" % (left // 60 + 1) if left >= 60 else "%d s" % left), update=True)
	if errors:
		raise RemoteError("upload of %s stopped (%s). Submit again to resume." % (name, errors[0]))
	have = run_remote("truncate -s %d %s && stat -c %%s %s" % (size, q, q)).strip()
	if have != str(size):
		raise RemoteError("upload of %s is incomplete (%s of %d bytes). Submit again to resume." % (name, have, size))
	run_remote("mv -f %s %s" % (q, rpath(dest)))
	s2 = load_json("uploads.json", {})
	s2.pop(key, None)
	save_json("uploads.json", s2)
	if log:
		log("%s: uploaded in %d s (%.1f MB/s)" % (name, time.time() - t0, (size - base) / max(time.time() - t0, 1e-3) / 1e6))
	return "uploaded"


def set_windows_awake(on):
	"""Keep a Windows PC from sleeping during an upload (SetThreadExecutionState)."""
	if not WINDOWS:
		return False
	try:
		import ctypes
		ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
		ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | (ES_SYSTEM_REQUIRED if on else 0))
		return True
	except Exception:
		return False


def stream_upload(local, name, size, q, start, log):
	check_wake()
	errf = tempfile.TemporaryFile()
	proc = subprocess.Popen(["ssh"] + ssh_base() + FAST_CIPHERS + [target(), "cat %s %s" % (">>" if start else ">", q)],
							stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=errf)
	sent, t0, last = start, time.time(), 0.0
	try:
		with open(local, "rb") as f:
			f.seek(start)
			while True:
				buf = f.read(4 << 20)
				if not buf:
					break
				proc.stdin.write(buf)
				sent += len(buf)
				now = time.time()
				if log and (now - last > 2 or sent == size):
					last = now
					rate = (sent - start) / max(now - t0, 1e-3)
					left = (size - sent) / rate if rate > 0 else 0
					log("%s: %s of %s (%d%%), %.1f MB/s, about %s left" % (
						name, fmt_bytes(sent), fmt_bytes(size), 100 * sent // size, rate / 1e6,
						"%d min" % (left // 60 + 1) if left >= 60 else "%d s" % left), update=True)
		proc.stdin.close()
	except (BrokenPipeError, OSError):
		pass  # ssh went away: the error is reported below
	rc = proc.wait()
	errf.seek(0)
	err = errf.read().decode(errors="replace").strip()
	if rc != 0:
		raise RemoteError("upload of %s stopped at %s of %s (%s). Submit again to resume." % (
			name, fmt_bytes(sent), fmt_bytes(size), err or "connection lost"))
	have = run_remote("stat -c %%s %s" % q).strip()
	if have != str(size):
		raise RemoteError("upload of %s is incomplete (%s of %d bytes). Submit again to resume." % (name, have, size))
	return "uploaded"


def download(remote_file, local_dir):
	os.makedirs(local_dir, exist_ok=True)
	if is_local():
		shutil.copy(os.path.expanduser(remote_file), local_dir)
		return
	args = ["scp", "-q", "-p"] + ssh_base() + [target() + ":" + scp_path(remote_file), local_dir + os.sep]
	p = subprocess.run(args, capture_output=True, text=True)
	if p.returncode != 0:
		raise RemoteError("download of %s failed: %s" % (remote_file, p.stderr.strip()))


def write_remote_file(path, text):
	if is_local():
		with open(os.path.expanduser(path), "w", newline="\n") as f:
			f.write(text)
		return
	args = ["ssh"] + ssh_base() + [target(), "cat > " + rpath(path)]
	# bytes, not text: in text mode Windows would send \r\n line endings, which the cluster programs don't accept
	for wait in (5, 15, 30, 60, 0):
		p = subprocess.run(args, input=text.replace("\r\n", "\n").encode("utf-8"), capture_output=True, timeout=60)
		if not wait or not refused(p.returncode, p.stderr.decode(errors="replace")):
			break
		time.sleep(wait)  # the cluster refused the connection: nothing was written yet
	if p.returncode != 0:
		raise RemoteError("couldn't write %s: %s" % (path, p.stderr.decode(errors="replace").strip()))


def sbatch(args_str, env=None):
	"""Submit a job, returns the job id."""
	env_str = " ".join("%s=%s" % (k, shlex.quote(v)) for k, v in (env or {}).items())
	out = run_remote((("export " + env_str + "; ") if env_str else "") + "sbatch --parsable " + args_str, retry=False)  # never submit twice
	m = re.search(r"(\d+)", out.strip().splitlines()[-1] if out.strip() else "")
	if not m:
		raise RemoteError("sbatch didn't return a job id: " + out)
	return m.group(1)


def slurm_common(partition):
	s = "--partition=" + shlex.quote(partition)
	if CONFIG["account"].strip():
		s += " --account=" + shlex.quote(CONFIG["account"].strip())
	return s


################################################################################
#                                   namelist                                   #
################################################################################

def nml_str(v):
	if "'" in v:
		raise ValueError("quotes aren't allowed in names: " + v)
	return "'" + v + "'"


def nml_bool(v):
	return ".TRUE." if v else ".FALSE."


def build_namelist(p, rdir, idir=None):
	"""Namelist text for a job (every line starts with exactly one space, as IndexEBSD requires)."""
	pat = p.get("patfile_remote") or remote_name(p["patfile"])
	ent = []
	add = lambda k, v: ent.append(" %-11s = %s" % (k, v))
	add("ipath", nml_str((idir or rdir) + "/"))  # uploaded patterns (scratch)
	add("patfile", nml_str(pat))
	if p.get("patdset"):
		add("patdset", nml_str(p["patdset"]))
	add("masterfile", ", ".join(nml_str(m) for m in p["masterfiles"]))
	add("patdims", "%d, %d" % (int(p["patw"]), int(p["path"])))
	add("circmask", str(int(p.get("circmask", -1))))
	add("gausbckg", nml_bool(p.get("gausbckg", False)))
	add("nregions", str(int(p.get("nregions", 10))))
	add("delta", repr(float(p.get("delta") or 59.2 * 640 / float(p["patw"]))))
	add("pctr", "%s, %s, %s" % (float(p["pcx"]), float(p["pcy"]), float(p["pcz"])))
	add("vendor", nml_str(p.get("vendor", "EDAX")))
	add("thetac", repr(float(p.get("thetac", 10))))
	if p.get("cols") and p.get("rows") and p.get("xstep"):
		# numbers (read from the .ang by this app and shown to the user) rather than the .ang itself:
		# IndexEBSD's .ang reader rejects headers it doesn't know and partial scans
		add("scandims", "%d, %d, %s, %s" % (int(p["cols"]), int(p["rows"]), float(p["xstep"]), float(p.get("ystep") or p["xstep"])))
		hexg = p.get("hexgrid")  # [NCOLS_ODD, NCOLS_EVEN]: hex scan, indexed as a square grid of the shorter rows
		if hexg:
			if int(p["cols"]) != min(int(hexg[0]), int(hexg[1])):
				raise ValueError("for a hex grid scan the columns must be the shorter row length (%d)" % min(int(hexg[0]), int(hexg[1])))
			add("hexgrid", "%d, %d" % (int(hexg[0]), int(hexg[1])))
	elif p.get("angfile"):
		add("scandims", nml_str(remote_name(p["angfile"])))
	else:
		raise ValueError("enter the scan size (columns, rows, step) or choose the .ang file")
	roi = (p.get("roi") or "").strip()
	if roi and not re.fullmatch(r"i?e?[0-9 ,]+", roi):
		raise ValueError("region of interest must look like 'x0, y0, width, height'")
	add("roimask", nml_str(roi))
	add("bw", str(int(p.get("bw", 127))))
	add("normed", nml_bool(p.get("normed", True)))
	add("refine", nml_bool(p.get("refine", True)))
	avg = p.get("average", "none")
	add("npar", str(int(p.get("avg_radius", 1))) if avg == "npar" else "0")
	add("nlpar", str(int(p.get("avg_radius", 3))) if avg == "nlpar" else "0")
	add("nlparlambda", repr(float(p.get("nlpar_lambda", 0.7))))
	add("nthread", "0")
	add("batchsize", "0")
	add("opath", nml_str(rdir + "/"))  # results (home)
	add("datafile", nml_str(p["name"] + "_sphinx.h5"))
	add("vendorfile", nml_str(p["name"] + "_sphinx.ang"))
	add("ipfmap", nml_str(p["name"] + "_ipf.png"))
	add("qualmap", nml_str(p["name"] + "_qual.png"))
	return " &EMSphInx\n" + ",\n".join(ent) + "\n /\n"


################################################################################
#                                 background tasks                             #
################################################################################

TASKS = {}
TASKS_LOCK = threading.Lock()


def start_task(title, func):
	tid = secrets.token_hex(4)
	t = {"id": tid, "title": title, "status": "running", "log": [], "result": None, "started": time.time()}
	with TASKS_LOCK:
		TASKS[tid] = t

	def log(msg, update=False):
		"""Add a line; update=True overwrites the previous line if it was also an update (progress)."""
		line = time.strftime("%H:%M:%S ") + msg
		if update and t.get("updating") and t["log"]:
			t["log"][-1] = line
		else:
			t["log"].append(line)
		t["updating"] = update

	def runner():
		try:
			t["result"] = func(log)
			t["status"] = "done"
		except Exception as e:  # report every failure to the UI
			log("error: " + privacy_hint(e))
			t["status"] = "failed"
	threading.Thread(target=runner, daemon=True).start()
	return tid


################################################################################
#                                     actions                                  #
################################################################################

def act_status(_):
	st = {"host": CONFIG["host"], "connected": False}
	try:
		out = run_remote(
			'echo "user=$USER"; echo "home=$HOME"; '
			'cd %s 2>/dev/null && echo "commit=$(git log --oneline -1 2>/dev/null)" ; '
			'test -x %s/IndexEBSD && echo built=1 || echo built=0; '
			'command -v sbatch > /dev/null && echo slurm=1 || echo slurm=0' % (rpath(CONFIG["src"]), rpath(CONFIG["build"])), timeout=30)
		st["connected"] = True
		for line in out.splitlines():
			if "=" in line:
				k, v = line.split("=", 1)
				st[k] = v
	except RemoteError as e:
		st["error"] = str(e)
	return st


def find_opkssh():
	"""opkssh binary (apps started from Finder have a minimal PATH, so look in the usual places too)."""
	given = os.path.expanduser(CONFIG.get("opkssh_path", "").strip().strip('"'))
	if given:
		return given if os.path.isfile(given) else None
	dirs = os.environ.get("PATH", "").split(os.pathsep)
	if WINDOWS:
		import glob
		home, local = os.path.expanduser("~"), os.environ.get("LOCALAPPDATA", "")
		dirs += [home, os.path.join(home, "bin"), os.path.join(home, "Downloads"), os.path.join(home, "Desktop"),
				 os.path.join(local, "opkssh"), os.path.join(local, "Microsoft", "WinGet", "Links"),
				 os.path.join(os.environ.get("ProgramFiles", r"C:\Program Files"), "opkssh"), os.path.join(home, "scoop", "shims")]
		for d in dirs:  # also the downloaded name, e.g. opkssh-windows-amd64.exe
			if d:
				hits = sorted(glob.glob(os.path.join(d, "opkssh*.exe")))
				if hits:
					return hits[0]
		hits = sorted(glob.glob(os.path.join(local, "Microsoft", "WinGet", "Packages", "*", "opkssh*.exe")))
		return hits[0] if hits else None
	else:
		names = ["opkssh"]
		dirs += ["/usr/local/bin", "/opt/homebrew/bin", os.path.expanduser("~/bin"), os.path.expanduser("~/.local/bin")]
	for d in dirs:
		for n in names:
			f = os.path.join(d, n)
			if d and os.path.isfile(f) and os.access(f, os.X_OK):
				return f
	return None


OPKSSH_URL = "https://github.com/openpubkey/opkssh/releases/latest/download/opkssh-windows-amd64.exe"


def act_opkssh(_):
	"""Windows: check for opkssh, and download it into the user folder if it is missing."""
	if not WINDOWS:
		raise RuntimeError("this button is for Windows; on a Mac use WSU's install_opkssh_mac_or_linux.sh")

	def work(log):
		opk = find_opkssh()
		if opk:
			log("opkssh found: " + opk)
		else:
			opk = os.path.join(os.path.expanduser("~"), "opkssh.exe")
			log("opkssh not found, downloading it from GitHub (openpubkey/opkssh, latest release) ...")
			tmp = opk + ".download"
			try:
				with urllib.request.urlopen(OPKSSH_URL, timeout=120) as resp, open(tmp, "wb") as f:
					shutil.copyfileobj(resp, f)
			except Exception as e:
				raise RuntimeError("download failed (%s). Download it yourself from %s, rename it to opkssh.exe and put it in %s"
								   % (e, OPKSSH_URL, os.path.dirname(opk)))
			if os.path.getsize(tmp) < 1000000:
				os.remove(tmp)
				raise RuntimeError("the download is too small to be opkssh; try again later")
			os.replace(tmp, opk)
			log("installed: %s (%s)" % (opk, fmt_bytes(os.path.getsize(opk))))
		p = subprocess.run([opk, "--version"], capture_output=True, text=True, timeout=30)
		if p.returncode != 0:
			p = subprocess.run([opk, "--help"], capture_output=True, text=True, timeout=30)
		ver = (p.stdout or p.stderr).strip().splitlines()
		if p.returncode != 0:
			raise RuntimeError("opkssh is there but doesn't run: " + "\n".join(ver)[-500:])
		log("works: " + (ver[0] if ver else "ok"))
		with CONFIG_LOCK:
			CONFIG["opkssh_path"] = opk
			save_json("config.json", CONFIG)
		st = opk_provider_status()
		if st["has_provider"]:
			log("WSU login settings: already in " + st["file"])
		elif CONFIG.get("host", "").strip() == "kamiak.wsu.edu":
			act_opkconfig({"wsu": True})
			log("WSU login settings: written to " + st["file"])
		log("Next: click Log in.")
		return {"path": opk}
	return {"task": start_task("opkssh", work)}


# WSU's Kamiak opkssh client settings (from WSU's install_opkssh_config_windows.bat)
WSU_OPK_CONFIG = """---
default_provider: kamiak
providers:
  - alias: kamiak
    issuer: https://login.wsu.edu/oauth2/aus18n9gii5V1ph4X2p8
    client_id: 0oa182n0wke10k79f2p8
    scopes: openid email profile circ.hpc.user.access
    access_type: offline
    redirect_uris:
      - http://localhost:3000/login-callback
      - http://localhost:10001/login-callback
      - http://localhost:11110/login-callback
    send_access_token: false
"""


def opk_config_path():
	return os.path.join(os.path.expanduser("~"), ".opk", "config.yml")


def opk_provider_status():
	prov = CONFIG.get("opk_provider", "").strip() or "kamiak"
	try:
		with open(opk_config_path(), encoding="utf-8") as f:
			text = f.read()
	except OSError:
		return {"file": opk_config_path(), "exists": False, "has_provider": False, "provider": prov}
	has = re.search(r"alias:\s*['\"]?%s['\"]?\s*$" % re.escape(prov), text, re.M) is not None
	return {"file": opk_config_path(), "exists": True, "has_provider": has, "provider": prov}


def extract_opk_config(text):
	"""The opkssh client config (YAML with 'providers:') from a config.yml, or from the heredoc in WSU's install script."""
	if re.search(r"^providers:", text, re.M) and not text.startswith("#!"):
		return text
	if re.search(r"^\s*echo\s+providers:", text, re.M | re.I):  # Windows .bat: (echo ... ) > config.yml
		lines = [m.group(1) for m in re.finditer(r"^\(?\s*echo[ (](.*)$", text, re.M | re.I)]
		try:
			start = next(i for i, l in enumerate(lines) if l.strip() in ("---", "default_provider: kamiak") or l.startswith("default_provider"))
		except StopIteration:
			start = 0
		yml = [l.rstrip() for l in lines[start:] if l.strip() and not l.strip().startswith("#") or l.strip() == "---"]
		yml = [l for l in yml if not l.lstrip().startswith("#")]
		if any(l.startswith("providers:") for l in yml):
			end = max(i for i, l in enumerate(yml) if l.startswith(" ") or l.startswith("providers") or l.startswith("default") or l == "---")
			return "\n".join(yml[:end + 1]) + "\n"
	for m in re.finditer(r"<<-?\s*['\"]?(\w+)['\"]?[^\n]*\n(.*?)\n\s*\1\s*$", text, re.S | re.M):
		if re.search(r"^\s*providers:", m.group(2), re.M):
			return m.group(2).replace("$HOME", os.path.expanduser("~")) + "\n"
	return None


def provider_yaml(alias, issuer, client_id, client_secret, scopes):
	lines = ["default_provider: " + alias, "", "providers:", "  - alias: " + alias,
			 "    issuer: " + issuer, "    client_id: " + client_id]
	if client_secret:
		lines.append("    client_secret: " + client_secret)
	lines += ["    scopes: " + (scopes or "openid email profile offline_access"), "    access_type: offline", "    prompt: consent",
			  "    redirect_uris:", "      - http://localhost:3000/login-callback",
			  "      - http://localhost:10001/login-callback", "      - http://localhost:11110/login-callback"]
	return "\n".join(lines) + "\n"


def act_opkconfig(p):
	"""Show / set up the opkssh provider settings (%USERPROFILE%\\.opk\\config.yml)."""
	if p.get("wsu"):
		text = WSU_OPK_CONFIG
	elif p.get("file"):
		path = os.path.expanduser(p["file"].strip().strip('"'))
		with open(path, encoding="utf-8", errors="replace") as f:
			text = extract_opk_config(f.read())
		if not text:
			raise RuntimeError("no opkssh provider settings ('providers:') found in " + path +
							   ". Choose WSU's install script (install_opkssh_mac_or_linux.sh) or a config.yml from a computer where opkssh login kamiak works.")
	elif p.get("issuer"):
		issuer, cid = p["issuer"].strip(), p.get("client_id", "").strip()
		if not issuer.startswith("https://") or not cid:
			raise RuntimeError("enter the issuer (an https:// address) and the client ID")
		prov = CONFIG.get("opk_provider", "").strip() or "kamiak"
		text = provider_yaml(prov, issuer, cid, p.get("client_secret", "").strip(), p.get("scopes", "").strip())
	else:
		return opk_provider_status()
	dest = opk_config_path()
	os.makedirs(os.path.dirname(dest), exist_ok=True)
	if os.path.exists(dest):
		shutil.copyfile(dest, dest + ".bak")
	with open(dest, "w", encoding="utf-8") as f:
		f.write(text)
	st = opk_provider_status()
	st["message"] = "saved " + dest + ("" if st["has_provider"] else " (but it has no provider named '%s': check the opkssh provider setting)" % st["provider"])
	return st


def act_login(_):
	if is_local():
		return {"message": "local mode: no login needed"}
	prov = CONFIG.get("opk_provider", "").strip()
	opk = find_opkssh() if prov else None
	if opk:
		# Okta login in the browser (valid ~24 h), then open the shared ssh connection without any prompt
		def work(log):
			log("opening the Okta login page in your browser (%s login %s) ..." % (os.path.basename(opk), prov))
			p = subprocess.run([opk, "login", prov], capture_output=True, text=True, timeout=600)
			if p.returncode != 0:
				raise RemoteError("opkssh login failed: " + (p.stderr.strip() or p.stdout.strip())[-800:])
			log("Okta login done, connecting to " + CONFIG["host"])
			drop_connection()  # drop an expired connection
			remote_home.cache = None
			run_remote("true", timeout=60)
			log("connected")
			return {"connected": True}
		return {"task": start_task("Log in", work), "message": "Finish the Okta login in your browser."}
	if prov and not opk:
		note = ("opkssh was not found: set its full path in 'opkssh program' on this tab (or put opkssh.exe in your user folder). "
				"Falling back to a password login, which on Windows only works for that one window.\n" if WINDOWS else
				"opkssh was not found (install it with WSU's install_opkssh_mac_or_linux.sh), falling back to a Terminal login.\n")
	else:
		note = ""
	cmd = "ssh " + " ".join(shlex.quote(o) for o in ssh_base(batch=False)) + " -o ControlMaster=yes -N " + shlex.quote(target())
	banner = "echo 'Log in to %s below. Keep this window open while you use EMSphInx Remote (it can be minimized).'; " % CONFIG["host"]
	if WINDOWS:
		# no connection sharing on Windows: log in once in a console so the host key is accepted; the app's own
		# commands then need key-based login (opkssh or an ssh key in %USERPROFILE%\\.ssh)
		# the remote command as separate words: Windows ssh would quote one argument with spaces as a single word
		wcmd = subprocess.list2cmdline(["ssh", "-o", "ConnectTimeout=15", target(), "echo", "Logged", "in.", "You", "can", "close", "this", "window."])
		subprocess.Popen(["cmd.exe", "/k", wcmd], creationflags=getattr(subprocess, "CREATE_NEW_CONSOLE", 0x10))
		return {"message": note + "A console window opened. Log in there, then click Check connection. "
				"(Without opkssh, the app needs an ssh key on Windows: password logins can't be shared between commands.)"}
	if sys.platform == "darwin":
		script = banner + cmd
		subprocess.run(["osascript", "-e", 'tell application "Terminal" to do script ' + json.dumps(script),
						"-e", 'tell application "Terminal" to activate'], check=False)
		return {"message": note + "A Terminal window opened. Log in there, then click Check connection."}
	return {"message": note + "Run this in a terminal, log in, then click Check connection:\n" + cmd}


def act_logout(_):
	drop_connection()
	remote_home.cache = None
	return {"message": "disconnected"}


def act_config(p):
	with CONFIG_LOCK:
		if p.get("set"):
			for k in DEFAULTS:
				if k in p["set"]:
					CONFIG[k] = str(p["set"][k]).strip()
			save_json("config.json", CONFIG)
			remote_home.cache = None
	out = dict(CONFIG)
	out["_platform"] = sys.platform
	return out


def act_choose(p):
	"""Native file / folder picker (macOS, Windows). kind "files" picks several (returns paths)."""
	kind = p.get("kind", "file")
	if kind == "files":
		if WINDOWS:
			t = p.get("prompt", "Choose files").replace("'", "''")
			ps = ("Add-Type -AssemblyName System.Windows.Forms; $d = New-Object System.Windows.Forms.OpenFileDialog; $d.Multiselect = $true; "
				  "$d.Title = '%s'; $d.Filter = 'Pattern files (*.up1;*.up2;*.ebsp;*.h5;*.oh5)|*.up1;*.up2;*.ebsp;*.h5;*.oh5|All files (*.*)|*.*'; "
				  "if ($d.ShowDialog((New-Object System.Windows.Forms.Form -Property @{TopMost=$true})) -eq 'OK') { $d.FileNames }" % t)
			r = subprocess.run(["powershell", "-NoProfile", "-STA", "-Command", ps], capture_output=True, text=True)
			return {"paths": [l.strip() for l in r.stdout.splitlines() if l.strip()]}
		if sys.platform == "darwin":
			scr = ('set out to ""\nrepeat with f in (choose file with prompt %s with multiple selections allowed)\n'
				   'set out to out & POSIX path of f & linefeed\nend repeat\nreturn out' % json.dumps(p.get("prompt", "Choose files")))
			r = subprocess.run(["osascript", "-e", scr], capture_output=True, text=True)
			return {"paths": [l.strip() for l in r.stdout.splitlines() if l.strip()]}
		raise RuntimeError("the file picker needs macOS or Windows, type the paths instead")
	prompt = p.get("prompt", "Choose a file")
	if WINDOWS:
		return {"path": windows_choose(kind, prompt)}
	if sys.platform != "darwin":
		raise RuntimeError("the file picker needs macOS or Windows, type the path instead")
	what = "choose folder" if kind == "folder" else "choose file"
	r = subprocess.run(["osascript", "-e", 'POSIX path of (%s with prompt %s)' % (what, json.dumps(prompt))], capture_output=True, text=True)
	if r.returncode != 0:
		return {"path": ""}  # cancelled
	return {"path": r.stdout.strip()}


def windows_choose(kind, prompt):
	"""Native Windows file / folder dialog (through PowerShell, so no extra Python modules are needed)."""
	t = prompt.replace("'", "''")
	if kind == "folder":
		ps = ("Add-Type -AssemblyName System.Windows.Forms; $d = New-Object System.Windows.Forms.FolderBrowserDialog; "
			  "$d.Description = '%s'; $d.ShowNewFolderButton = $true; "
			  "if ($d.ShowDialog((New-Object System.Windows.Forms.Form -Property @{TopMost=$true})) -eq 'OK') { $d.SelectedPath }" % t)
	else:
		ps = ("Add-Type -AssemblyName System.Windows.Forms; $d = New-Object System.Windows.Forms.OpenFileDialog; "
			  "$d.Title = '%s'; $d.Filter = 'All files (*.*)|*.*'; "
			  "if ($d.ShowDialog((New-Object System.Windows.Forms.Form -Property @{TopMost=$true})) -eq 'OK') { $d.FileName }" % t)
	r = subprocess.run(["powershell", "-NoProfile", "-STA", "-Command", ps], capture_output=True, text=True)
	return r.stdout.strip() if r.returncode == 0 else ""


def open_folder(path):
	if sys.platform == "darwin":
		subprocess.run(["open", path])
	elif WINDOWS:
		os.startfile(path)


_ANG_OK = {}


def usable_ang(ang):
	"""False for an .ang this app converted badly before: no scan size, or phase numbers that
	the header doesn't list (older converters shifted 1-based .osc phases once more)."""
	key = (ang, os.path.getmtime(ang))
	if key not in _ANG_OK:
		ok = read_ang_header(ang).get("cols", 0) > 1
		listed = set()
		if ok:
			with open(ang, "r", errors="replace") as f:
				for line in f:
					if line.startswith("#"):
						q = line[1:].replace(":", " ").split()
						if len(q) >= 2 and q[0].lower() == "phase" and q[1].isdigit():
							listed.add(int(q[1]))
						continue
					if len(listed) < 2:
						break
					q = line.split()
					if len(q) > 7 and q[7].lstrip("-").isdigit() and int(q[7]) > max(listed):
						ok = False
						break
		_ANG_OK.clear()
		_ANG_OK[key] = ok
	return _ANG_OK[key]


def scan_file(path):
	"""The .ang to use for a scan file: an OIM .osc is converted to an .ang first.

	The .ang goes next to the .osc with the same name (an .ang already there, e.g. OIM's own
	export, is used as it is), or into this app's folder if the data folder can't be written.
	Returns (path of the .ang, note for the user or "")."""
	if not path.lower().endswith(".osc"):
		return path, ""
	if not os.path.isfile(path):
		raise RuntimeError(".osc file not found: " + path)
	ang = os.path.splitext(path)[0] + ".ang"
	if os.path.isfile(ang) and os.path.getmtime(ang) >= os.path.getmtime(path) and usable_ang(ang):
		return ang, "using %s (next to the .osc)" % os.path.basename(ang)
	conv = os.path.join(config_dir(), "converted", os.path.basename(ang))
	if os.path.isfile(conv) and os.path.getmtime(conv) >= os.path.getmtime(path) and usable_ang(conv):
		return conv, "using %s (converted before)" % conv
	sys.path.insert(0, HERE)
	try:
		import osc2ang
	finally:
		sys.path.remove(HERE)
	if os.path.exists(ang) and not usable_ang(ang) and os.path.getmtime(ang) >= os.path.getmtime(path):
		pass  # our own earlier, faulty conversion: convert again in its place
	elif os.path.exists(ang) or not os.access(os.path.dirname(path) or ".", os.W_OK):
		d = os.path.join(config_dir(), "converted")
		os.makedirs(d, exist_ok=True)
		ang = os.path.join(d, os.path.basename(ang))
	try:
		osc2ang.convert(path, ang)
	except ValueError as e:
		raise RuntimeError("couldn't read %s: %s (export an .ang from OIM instead)" % (os.path.basename(path), e))
	return ang, "converted %s to %s" % (os.path.basename(path), ang)


def find_scan_file(pat):
	"""The .ang (or else .osc) next to a pattern file (or image folder): same name, or the folder's only one."""
	if os.path.isdir(pat):
		pat = pat.rstrip("/\\")
		for ext in (".ang", ".osc"):
			if os.path.isfile(pat + ext):
				return pat + ext
		pat += ".folder"  # so splitext below keeps the whole folder name
	d = os.path.dirname(pat)
	for ext in (".ang", ".osc", ".ANG", ".OSC"):  # same name first: .ang, else .osc
		guess = os.path.splitext(pat)[0] + ext
		if os.path.isfile(guess):
			return guess
	# otherwise the folder's only scan (an .osc and the .ang converted from it count as one)
	scans = {}
	for f in os.listdir(d or "."):
		stem, ext = os.path.splitext(f)
		if ext.lower() in (".ang", ".osc") and not stem.endswith("_sphinx"):
			scans.setdefault(stem, {})[ext.lower()] = f
	if len(scans) == 1:
		only = list(scans.values())[0]
		return os.path.join(d, only.get(".ang") or only[".osc"])
	return ""


def act_inspect(p):
	out = {}
	pat = os.path.expanduser(p.get("patfile", "").strip())
	ang = os.path.expanduser(p.get("angfile", "").strip())
	if not pat and ang:  # images in a folder named like the scan file
		folder = os.path.splitext(ang)[0]
		if jpgscan.is_image_folder(folder):
			pat = out["patfile"] = folder
	if pat:
		if os.path.isdir(pat) and not jpgscan.is_image_folder(pat):
			raise RuntimeError("no pattern images named <scan>_x#y#.jpg in " + pat)
		if not os.path.exists(pat):
			raise RuntimeError("pattern file not found: " + pat)
		out["pattern"] = read_pattern_header(pat)
		if not ang:
			ang = find_scan_file(pat)
	if ang:
		ang, note = scan_file(ang)
		out["angfile"] = ang
		if note:
			out["converted"] = note
		if not os.path.isfile(ang):
			raise RuntimeError(".ang file not found: " + ang)
		out["ang"] = read_ang_header(ang)
	return out


PATTERN_EXTS = (".up1", ".up2", ".ebsp", ".h5", ".oh5")


def act_listscans(p):
	"""Pattern files in a folder (for batch jobs)."""
	d = os.path.expanduser(p.get("dir", "").strip())
	if not os.path.isdir(d):
		raise RuntimeError("folder not found: " + d)
	return {"paths": sorted(os.path.join(d, f) for f in os.listdir(d)
							if f.lower().endswith(PATTERN_EXTS) or jpgscan.is_image_folder(os.path.join(d, f)))}


def act_ipfmap(p):
	ang = os.path.expanduser(p.get("angfile", "").strip())
	if not os.path.isfile(ang):
		raise RuntimeError("choose the .ang file to see the IPF map")
	ang = scan_file(ang)[0]  # an OIM .osc: the .ang converted from it
	hdr = read_ang_header(ang)
	out = dict(preview.ipf_map(ang, hdr))
	hexg = hdr.get("grid") == "HexGrid" and hdr.get("cols_even")
	out["patcols"] = min(hdr["cols"], hdr["cols_even"]) if hexg else hdr.get("cols")  # patterns per row in the file
	return out


def act_pattern(p):
	pat = os.path.expanduser(p.get("patfile", "").strip())
	cols, rows = int(p.get("cols") or 0), int(p.get("rows") or 0)
	if os.path.isdir(pat):
		if not cols or not rows:
			raise RuntimeError("enter the scan size (or choose the .ang / .osc) to see a pattern")
		info = jpgscan.folder_info(pat)
		imap = jpgscan.index_map(pat, cols, rows, p.get("xstep"), p.get("ystep"), bool(p.get("hexgrid")))[0]
		return preview.pattern_preview_images(pat, imap, info["width"], info["height"], int(p.get("x", 0)), int(p.get("y", 0)), cols, rows, p)
	if not os.path.isfile(pat):
		raise RuntimeError("choose the pattern file to see a pattern")
	return preview.pattern_preview(pat, int(p.get("x", 0)), int(p.get("y", 0)), cols, rows, p)


def act_submit_batch(p):
	"""Submit several scans with the same settings, one job each (geometry and scan size read from each scan's files)."""
	files = [os.path.expanduser(f.strip()) for f in p.get("files", []) if f.strip()]
	if not files:
		raise RuntimeError("no scans in the batch")
	if not p.get("masterfiles"):
		raise RuntimeError("choose at least one material (master pattern)")
	jobs = []
	for f in files:
		q = dict(p, patfile=f, angfile="", name=os.path.splitext(os.path.basename(f))[0])
		# per scan: read from its own files below. The ROI is in points of the scan shown in the form,
		# so it doesn't carry over to scans of another size: batch scans are indexed whole
		for k in ("patw", "path", "cols", "rows", "xstep", "ystep", "hexgrid", "pcx", "pcy", "pcz", "thetac", "roi"):
			q.pop(k, None)
		info = act_inspect({"patfile": f})
		pat = info.get("pattern", {})
		if pat.get("width"):
			q["patw"], q["path"] = pat["width"], pat["height"]
		else:
			q["patw"], q["path"] = p.get("patw"), p.get("path")
		if info.get("angfile"):
			q["angfile"] = info["angfile"]
			a = info.get("ang", {})
			if "xstar" in a:
				q.update(pcx=a["xstar"], pcy=a["ystar"], pcz=a["zstar"], vendor="EDAX")
			if "thetac" in a:
				q["thetac"] = a["thetac"]
			if a.get("cols") and a.get("rows"):
				hexg = [a["cols"], a["cols_even"]] if a.get("grid") == "HexGrid" and a.get("cols_even") else None
				q.update(cols=min(hexg) if hexg else a["cols"], rows=a["rows"], xstep=a.get("xstep"), ystep=a.get("ystep") or a.get("xstep"), hexgrid=hexg)
		jobs.append(q)
	bad = [os.path.basename(q["patfile"]) for q in jobs if not q.get("patw") or q.get("pcx") is None or not (q.get("cols") or q.get("angfile"))]
	if bad:
		raise RuntimeError("these scans have no .ang next to them (pattern center / scan size unknown): " + ", ".join(bad))
	names = [q["name"] for q in jobs]
	if len(set(names)) != len(names):
		raise RuntimeError("two scans have the same file name: " + ", ".join(sorted(n for n in set(names) if names.count(n) > 1)))
	works = [prepare_submit(q) for q in jobs]

	def work(log):
		done, failed = [], []
		for i, (name, w) in enumerate(works):
			log("=== scan %d of %d: %s ===" % (i + 1, len(works), name))
			for attempt in range(4):
				try:
					done.append(w(log)["job"])
					break
				except Exception as e:
					# the cluster refused new connections for a while (often right after a big upload): wait, then
					# try this scan again; uploads resume where they stopped
					if attempt < 3 and any(k in str(e) for k in ("kex_exchange", "Connection reset", "Connection closed")):
						log("%s: the cluster refused the connection; trying again in %d s" % (name, 60 * (attempt + 1)))
						time.sleep(60 * (attempt + 1))
						continue
					failed.append(name)
					log("FAILED %s: %s" % (name, e))
					break
		log("batch done: %d submitted%s" % (len(done), (", failed: " + ", ".join(failed)) if failed else ""))
		if not done:
			raise RuntimeError("no scan of the batch was submitted")
		return {"jobs": done, "failed": failed}
	return {"task": start_task("Batch of %d scans" % len(works), work)}


def privacy_hint(e):
	"""macOS blocks reading Documents / Desktop / Downloads until the app is allowed to."""
	if sys.platform == "darwin" and isinstance(e, PermissionError):
		return (str(e) + ". macOS is blocking access to this folder: open System Settings > Privacy & Security > "
		        "Files and Folders (or Full Disk Access), allow EMSphInx Remote / python3, then try again.")
	return str(e)


def act_materials(p):
	cache = load_json("materials.json", {})
	if cache.get("list") and not p.get("refresh"):
		return cache
	out = run_remote("cd %s/SHTdatabase-master 2>/dev/null && find . -name '*.sht' | sort" % rpath(CONFIG["src"]), timeout=60)
	items = []
	for line in out.splitlines():
		line = line.strip()
		if not line:
			continue
		name = os.path.basename(line)
		m = re.search(r"\{([^}]*)\}", name)
		items.append({"file": name, "path": line[2:], "label": name[:-4], "kv": m.group(1) if m else ""})
	cache = {"list": items, "time": time.time()}
	save_json("materials.json", cache)
	return cache


SCRATCH_REUSE_DAYS = 12  # Kamiak deletes workspaces after 14 days: start a new one before then


def input_dir(log):
	"""Folder for uploads: a scratch workspace (made with mkworkspace and reused), a set folder, or None."""
	mode = (CONFIG.get("scratch") or "").strip()
	if mode.lower() in ("", "none", "off", "no"):
		return None
	if mode.lower() != "auto":
		d = abs_remote(mode)
		run_remote("mkdir -p %s" % rpath(d))
		return d
	if is_local():
		return None
	state = load_json("scratch.json", {})
	key = target()
	ws = state.get(key, {})
	if ws.get("path") and time.time() - ws.get("made", 0) < SCRATCH_REUSE_DAYS * 86400:
		if run_remote("test -d %s -a -w %s && echo ok || echo gone" % (rpath(ws["path"]), rpath(ws["path"]))).strip() == "ok":
			return ws["path"]
	if run_remote("command -v mkworkspace > /dev/null && echo yes || echo no").strip() != "yes":
		log("no mkworkspace on the cluster: uploads go to " + CONFIG["workdir"] + " (set Scratch for uploads on the Connection tab)")
		return None
	out = run_remote("mkworkspace -q -n emsphinx 2>&1 || mkworkspace -n emsphinx 2>&1", timeout=120)
	paths = [l.strip() for l in out.splitlines() if l.strip().startswith("/")]
	if not paths or run_remote("test -d %s && echo ok || echo no" % rpath(paths[-1])).strip() != "ok":
		raise RemoteError("couldn't create a scratch workspace with mkworkspace:\n" + out.strip()[-800:] +
						  "\nSet Scratch for uploads on the Connection tab to a folder (or none).")
	old = ws.get("path")
	state[key] = {"path": paths[-1], "made": time.time(), "previous": [p for p in ([old] if old else []) + ws.get("previous", []) if p][:3]}
	save_json("scratch.json", state)
	log("created scratch workspace %s for uploads (Kamiak deletes it after 2 weeks; results stay in %s)" % (paths[-1], CONFIG["workdir"]))
	return paths[-1]


def previous_scratch():
	"""Older scratch workspaces of this app (files there can be moved instead of uploaded again)."""
	return load_json("scratch.json", {}).get(target(), {}).get("previous", [])


def upload_images(p, folder, imap, naming, count, up1_size, idir, rdir, log):
	"""Get an image folder's patterns to the cluster as <name>.up1 (made there in the indexing job).

	The images go up as one .tar in scan order. The job runs a small script before IndexEBSD that unpacks
	it into the .up1 with JpgToUp1 (on the GPU node's CPUs) and then deletes the .tar.
	Returns the program the job script should run (that script, or IndexEBSD when the .up1 is there already)."""
	name = p["name"]
	exe = abs_remote(CONFIG["build"]) + "/IndexEBSD"
	conv = abs_remote(CONFIG["build"]) + "/JpgToUp1"
	up1 = idir + "/" + name + ".up1"
	tar_remote = name + "_images.tar"
	log("%s: %d images (%s in the names) for %d scan points" % (os.path.basename(folder), len(imap), naming, count))
	if len(imap) < count:
		log("%d scan points have no image: they are indexed as blank patterns" % (count - len(imap)))
	if run_remote("stat -c %%s %s 2>/dev/null || echo -1" % rpath(up1)).strip() == str(up1_size):
		log(name + ".up1: already made on the cluster")
		return exe
	if run_remote("test -x %s && echo ok || echo no" % rpath(conv)).strip() != "ok":
		raise RemoteError("EMSphInx on the cluster can't read image folders yet. Open Install & update, click "
						  "Update & build, wait for the build job, then submit again; nothing was uploaded.")
	st = os.stat(folder)
	key = "%s|%d|%d|%d" % (folder, len(imap), count, int(st.st_mtime))
	packed = load_json("packed.json", {})
	size = packed.get(key)
	have = run_remote("stat -c %%s %s 2>/dev/null || echo -1" % rpath(idir + "/" + tar_remote)).strip()
	local = os.path.join(config_dir(), "packed", tar_remote)
	if not (size and have == str(size)):  # not on the cluster complete yet: pack (or reuse the packed file)
		if not (size and os.path.isfile(local) and os.path.getsize(local) == size):
			os.makedirs(os.path.dirname(local), exist_ok=True)
			free = shutil.disk_usage(os.path.dirname(local)).free
			need = sum(os.path.getsize(os.path.join(folder, f)) for f in list(imap.values())[:200]) / min(200, len(imap)) * len(imap) * 1.05
			if free < need:
				raise RuntimeError("not enough free disk space to pack the images (%s needed, %s free on %s)" % (
					fmt_bytes(need), fmt_bytes(free), os.path.dirname(local)))
			size = jpgscan.pack(folder, imap, local, log)
			packed = load_json("packed.json", {})
			packed[key] = size
			save_json("packed.json", packed)
		log("uploading the images as %s (%s)" % (tar_remote, fmt_bytes(size)))
		log(tar_remote + ": " + upload(local, idir, log))
	try:
		os.remove(local)  # on the cluster now
	except OSError:
		pass
	# small script the job runs in place of IndexEBSD: make the .up1 first, then index
	script = rdir + "/" + name + "_unpack.sh"
	write_remote_file(script, "\n".join([
		"#!/bin/bash",
		"# made by EMSphInx Remote: unpack the uploaded images into a .up1, then run IndexEBSD",
		"set -e",
		"UP1=%s" % shlex.quote(up1),
		"TAR=%s" % shlex.quote(idir + "/" + tar_remote),
		"if [ ! -s \"$UP1\" ]; then",
		"\techo \"unpacking $(basename \"$TAR\") into $(basename \"$UP1\")\"",
		"\t%s \"$TAR\" \"$UP1\" %d \"${SLURM_CPUS_PER_TASK:-4}\"" % (shlex.quote(conv), count),
		"\trm -f \"$TAR\"",
		"fi",
		"exec %s \"$@\"" % shlex.quote(exe), ""]))
	run_remote("chmod +x %s" % rpath(script))
	log("the job unpacks the images into %s.up1 before indexing" % name)
	return script


def act_submit(p):
	name, work = prepare_submit(p)
	return {"task": start_task("Submit " + name, work)}


def prepare_submit(p):
	"""Check a job and return (name, work(log)) that uploads its files and submits it."""
	name = re.sub(r"[^A-Za-z0-9_.-]+", "_", p.get("name", "").strip()) or "scan"
	pat = os.path.expanduser(p["patfile"].strip())
	ang = os.path.expanduser((p.get("angfile") or "").strip())
	images = os.path.isdir(pat)
	if not images and not os.path.isfile(pat):
		raise RuntimeError("pattern file not found: " + pat)
	if ang:
		ang = scan_file(ang)[0]  # an .osc: its .ang
	if ang and not os.path.isfile(ang):
		raise RuntimeError(".ang file not found: " + ang)
	if not p.get("masterfiles"):
		raise RuntimeError("choose at least one material (master pattern)")
	p = dict(p, name=name, patfile=pat, angfile=ang)
	if images:  # one image per pattern: packed into a .tar here, turned into a .up1 on the cluster
		cols, rows = int(p.get("cols") or 0), int(p.get("rows") or 0)
		if not cols or not rows:
			raise RuntimeError("the scan size is needed for an image folder: choose the .ang / .osc or enter it")
		finfo = jpgscan.folder_info(pat)
		imap, naming = jpgscan.index_map(pat, cols, rows, p.get("xstep"), p.get("ystep"), bool(p.get("hexgrid")))
		count = cols * rows
		p["patfile_remote"] = name + ".up1"
		p["patw"], p["path"] = finfo["width"], finfo["height"]
		up1_size = 16 + finfo["width"] * finfo["height"] * count
	stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
	rdir_rel = CONFIG["workdir"].rstrip("/") + "/" + name
	gpus = max(1, int(p.get("gpus", 1)))
	cpus = max(1, int(p.get("cpus_per_gpu", 20))) * gpus
	hours = float(p.get("hours", 4))
	mem = max(8, int(p.get("mem_gb", 64)))
	mem_note = ""
	if p.get("average") in ("npar", "nlpar"):
		# averaging holds the patterns plus their 16 bit average in memory (about 3x an 8 bit file)
		need = int(math.ceil(3.2 * (up1_size if images else os.path.getsize(pat)) / 1e9 + 10))
		if need > mem:
			mem_note = "memory request raised from %d to %d GB: %s holds all patterns in memory" % (mem, need, p["average"].upper())
			mem = need

	def work(log):
		rdir = abs_remote(rdir_rel)
		script = CONFIG["src"].rstrip("/") + "/hpc/kamiak.slurm"
		if run_remote("grep -q EMSPHINX_MODULES %s && echo ok || echo old" % rpath(script)).strip() != "ok":
			raise RemoteError("EMSphInx on the cluster is out of date (its job script doesn't load the right modules). "
							  "Open Install & update, click Get latest version, then submit again; nothing was uploaded.")
		if p.get("gpufloat") and run_remote("grep -aq -- --gpu-float %s && echo ok || echo old" % rpath(abs_remote(CONFIG["build"]) + "/IndexEBSD")).strip() != "ok":
			raise RemoteError("Fast mode needs the latest EMSphInx on the cluster. Open Install & update, click "
							  "Update & build, wait for the build job to finish, then submit again; nothing was uploaded.")
		if mem_note:
			log(mem_note)
		log("creating " + rdir)
		run_remote("mkdir -p %s" % rpath(rdir))
		sdir = input_dir(log)
		idir = (sdir.rstrip("/") + "/" + name) if sdir else rdir
		if idir != rdir:
			run_remote("mkdir -p %s" % rpath(idir))
			log("uploads go to " + idir)
		# move files uploaded to the results folder before (frees the home quota), copy from old workspaces
		elsewhere = [(rdir, "mv")] + [(d.rstrip("/") + "/" + name, "cp") for d in previous_scratch()]
		exe_env = abs_remote(CONFIG["build"]) + "/IndexEBSD"
		if images:
			exe_env = upload_images(p, pat, imap, naming, count, up1_size, idir, rdir, log)
		for f in ([] if images else [pat]) + ([ang] if ang else []):
			log("uploading %s (%.1f MB)" % (os.path.basename(f), os.path.getsize(f) / 1e6))
			log(remote_name(f) + ": " + upload(f, idir, log, move_from=elsewhere))
		nml = build_namelist(p, rdir, idir)
		nml_name = name + ".nml"
		write_remote_file(rdir + "/" + nml_name, nml)
		log("wrote " + nml_name)
		args = "%s --gres=gpu:%d --cpus-per-task=%d --mem=%dG --time=%s --job-name=%s --chdir=%s --output=%s %s %s" % (
			slurm_common(CONFIG["gpu_partition"]), gpus, cpus, mem, slurm_time(hours), shlex.quote("emsphinx-" + name),
			rpath(rdir), rpath(rdir + "/" + name + "-%j.log"), rpath(CONFIG["src"] + "/hpc/kamiak.slurm"), shlex.quote(nml_name) + (" --gpu-float" if p.get("gpufloat") else ""))
		jid = sbatch(args, {"EMSPHINX_EXE": exe_env, "EMSPHINX_MODULES": CONFIG["modules"], "EMSPHINX_SRC": abs_remote(CONFIG["src"])})
		log("submitted job " + jid)
		job = {"id": jid, "kind": "index", "name": name, "dir": rdir, "inputs": idir, "log": rdir + "/" + name + "-" + jid + ".log",
			   "submitted": stamp, "host": CONFIG["host"], "outputs": [name + "_sphinx.ang", name + "_ipf.png", name + "_qual.png", name + "_sphinx.h5"],
			   "settings": {k: p.get(k) for k in ("masterfiles", "bw", "refine", "normed", "average", "avg_radius", "nlpar_lambda", "roi", "gpus", "gpufloat")}}
		with JOBS_LOCK:
			JOBS.insert(0, job)
		save_jobs()
		return {"job": jid}
	return name, work


def slurm_time(hours):
	m = max(1, int(round(hours * 60)))
	return "%d:%02d:00" % (m // 60, m % 60)


REPO_URL = "https://github.com/jvdm022/emsphinxcuda.git"
# the cluster copy of EMSphInx: the Windows app installs the windows-edition branch, the Mac app the claude branch
BRANCH = "windows-edition" if WINDOWS else "claude/great-goldberg-etnn26"


def act_maint(p):
	what = p.get("what")
	src = CONFIG["src"]
	env = {"EMSPHINX_MODULES": CONFIG["modules"], "EMSPHINX_SRC": abs_remote(src), "EMSPHINX_BUILD": abs_remote(CONFIG["build"])}
	logdir = abs_remote(CONFIG["workdir"]) + "/logs"
	run_remote("mkdir -p %s" % rpath(logdir))
	if what == "clone":
		out = run_remote("test -d %s/.git && echo exists || git clone -b %s %s %s 2>&1" % (rpath(src), BRANCH, REPO_URL, rpath(src)), timeout=600)
		return {"message": "EMSphInx is already on the cluster" if "exists" in out else out.strip()[-2000:]}
	if what in ("pull", "update_build"):
		# update on the login node (a job can't run a script that only the update brings)
		out = run_remote("cd %s && git fetch origin %s 2>&1 && (git checkout -q %s 2>/dev/null || git checkout -q -b %s FETCH_HEAD) "
						 "&& git merge --ff-only FETCH_HEAD 2>&1 && git log --oneline -1" % (rpath(src), BRANCH, BRANCH, BRANCH), timeout=300)
		if what == "pull":
			return {"message": out.strip()[-2000:]}
	if what in ("build", "update_build"):
		# on the GPU partition: Kamiak's CUDA modules only load on the GPU nodes.
		# An update only recompiles what changed: ask for 5 minutes, which starts much sooner in a busy queue.
		# The first build also compiles FFTW and everything else: keep the script's 45 minutes for that.
		built = run_remote("test -x %s/IndexEBSD && echo yes || echo no" % rpath(CONFIG["build"]), check=False).strip() == "yes"
		args = "%s --gres=gpu:1%s --chdir=%s --output=%s %s" % (slurm_common(CONFIG["gpu_partition"]), " --time=00:05:00" if built else "",
			rpath(logdir), rpath(logdir + "/build-%j.log"), rpath(src + "/hpc/build.slurm"))
		jid = sbatch(args, env)
		job = {"id": jid, "kind": "build", "name": "build" + (" + update" if what == "update_build" else ""), "dir": logdir,
			   "log": logdir + "/build-" + jid + ".log", "submitted": datetime.datetime.now().strftime("%Y%m%d-%H%M%S"), "host": CONFIG["host"], "outputs": []}
	elif what == "regress":
		args = "%s --chdir=%s --output=%s %s" % (slurm_common(CONFIG["gpu_partition"]), rpath(logdir), rpath(logdir + "/regress-%j.log"), rpath(src + "/hpc/regress.slurm"))
		jid = sbatch(args, env)
		job = {"id": jid, "kind": "regress", "name": "regression tests", "dir": logdir,
			   "log": logdir + "/regress-" + jid + ".log", "submitted": datetime.datetime.now().strftime("%Y%m%d-%H%M%S"), "host": CONFIG["host"], "outputs": []}
	else:
		raise RuntimeError("unknown action " + str(what))
	with JOBS_LOCK:
		JOBS.insert(0, job)
	save_jobs()
	return {"job": jid}


def act_jobs(_):
	"""Job list with live Slurm states."""
	with JOBS_LOCK:
		jobs = [dict(j) for j in JOBS[:60]]
	ids = [j["id"] for j in jobs if j.get("host") == CONFIG["host"]]
	states = {}
	if ids:
		try:
			out = run_remote("squeue -h -j %s -o '%%i|%%T|%%M|%%R' 2>/dev/null; sacct -n -P -X -j %s -o JobID,State,Elapsed 2>/dev/null" % (",".join(ids), ",".join(ids)), timeout=60, check=False)
			for line in out.splitlines():
				f = line.strip().split("|")
				if len(f) >= 3 and f[0].isdigit():
					st = states.setdefault(f[0], {})
					if len(f) == 4:  # squeue (live) wins over sacct
						st.update({"state": f[1], "elapsed": f[2], "reason": f[3], "live": True})
					elif not st.get("live"):
						st.update({"state": f[1].split()[0], "elapsed": f[2]})
		except RemoteError as e:
			return {"jobs": jobs, "error": str(e)}
	for j in jobs:
		j.update(states.get(j["id"], {}))
	return {"jobs": jobs}


def find_job(jid):
	with JOBS_LOCK:
		for j in JOBS:
			if j["id"] == jid:
				return j
	raise RuntimeError("unknown job " + jid)


def act_log(p):
	j = find_job(p["id"])
	out = run_remote("tail -n %d %s 2>/dev/null || echo '(no log yet - the job may still be waiting in the queue)'" % (int(p.get("lines", 200)), rpath(j["log"])), timeout=60)
	return {"log": out}


def act_cancel(p):
	j = find_job(p["id"])
	run_remote("scancel %s" % shlex.quote(j["id"]))
	return {"message": "cancel requested for job " + j["id"]}


def act_forget(p):
	with JOBS_LOCK:
		JOBS[:] = [j for j in JOBS if j["id"] != p["id"]]
	save_jobs()
	return {}


def act_download(p):
	j = find_job(p["id"])
	dest = os.path.join(os.path.expanduser(CONFIG["download_dir"]), j["name"] + "-" + j["id"])

	def work(log):
		got = []
		for f in j["outputs"] + [os.path.basename(j["log"])]:
			try:
				download(j["dir"] + "/" + f, dest)
				got.append(f)
				log("downloaded " + f)
			except RemoteError as e:
				log("skipped %s (%s)" % (f, str(e).splitlines()[0][:120]))
		if not got:
			raise RuntimeError("no result files found yet")
		open_folder(dest)
		return {"dir": dest, "files": got}
	return {"task": start_task("Download " + j["name"], work)}


def act_preview(p):
	"""Fetch the IPF map of a job into the app cache (served at /image/<id>)."""
	j = find_job(p["id"])
	cache = os.path.join(config_dir(), "previews")
	png = j["name"] + "_ipf.png"
	download(j["dir"] + "/" + png, cache)
	os.replace(os.path.join(cache, png), os.path.join(cache, j["id"] + ".png"))
	return {"url": "/image/" + j["id"] + "?t=" + str(int(time.time()))}


def act_task(p):
	with TASKS_LOCK:
		t = TASKS.get(p["id"])
	if not t:
		raise RuntimeError("unknown task")
	return {k: t[k] for k in ("id", "title", "status", "log", "result")}


def act_preview_nml(p):
	p = dict(p, name=re.sub(r"[^A-Za-z0-9_.-]+", "_", p.get("name", "").strip()) or "scan")
	rdir = CONFIG["workdir"].rstrip("/") + "/" + p["name"]
	mode = (CONFIG.get("scratch") or "").strip()
	idir = None if mode.lower() in ("", "none", "off", "no") else ("<scratch workspace>" if mode.lower() == "auto" else mode.rstrip("/")) + "/" + p["name"]
	return {"nml": build_namelist(p, rdir, idir)}


ACTIONS = {
	"status": act_status, "login": act_login, "opkssh": act_opkssh, "opkconfig": act_opkconfig, "listscans": act_listscans, "ipfmap": act_ipfmap, "pattern": act_pattern, "submit_batch": act_submit_batch, "logout": act_logout, "config": act_config, "choose": act_choose,
	"inspect": act_inspect, "materials": act_materials, "submit": act_submit, "maint": act_maint, "jobs": act_jobs,
	"log": act_log, "cancel": act_cancel, "forget": act_forget, "download": act_download, "preview": act_preview,
	"task": act_task, "nml": act_preview_nml,
}

################################################################################
#                                  web server                                  #
################################################################################

TOKEN = secrets.token_urlsafe(24)
HERE = os.path.dirname(os.path.abspath(__file__))


class Handler(BaseHTTPRequestHandler):
	server_version = "EMSphInxRemote/" + VERSION

	def log_message(self, fmt, *args):  # quiet
		pass

	def send(self, code, body, ctype="application/json"):
		if isinstance(body, str):
			body = body.encode()
		self.send_response(code)
		self.send_header("Content-Type", ctype)
		self.send_header("Content-Length", str(len(body)))
		self.send_header("Cache-Control", "no-store")
		self.send_header("X-Content-Type-Options", "nosniff")
		self.send_header("Referrer-Policy", "no-referrer")
		self.end_headers()
		self.wfile.write(body)

	def host_ok(self):
		h = (self.headers.get("Host") or "").split(":")[0]
		return h in ("127.0.0.1", "localhost")  # blocks DNS rebinding

	def do_GET(self):
		if not self.host_ok():
			return self.send(403, "forbidden", "text/plain")
		url = urllib.parse.urlparse(self.path)
		q = urllib.parse.parse_qs(url.query)
		if url.path == "/":
			if q.get("token", [""])[0] != TOKEN:
				return self.send(403, "Open EMSphInx Remote from its app icon (the address must contain the access token).", "text/plain")
			with open(os.path.join(HERE, "ui.html"), encoding="utf-8") as f:
				html = f.read().replace("__TOKEN__", TOKEN).replace("__VERSION__", VERSION)
			return self.send(200, html, "text/html; charset=utf-8")
		m = re.fullmatch(r"/image/(\d+)", url.path)
		if m and q.get("token", [""])[0] == TOKEN:
			f = os.path.join(config_dir(), "previews", m.group(1) + ".png")
			if os.path.isfile(f):
				with open(f, "rb") as fh:
					return self.send(200, fh.read(), "image/png")
		return self.send(404, "not found", "text/plain")

	def do_POST(self):
		if not self.host_ok() or self.headers.get("X-Token") != TOKEN:
			return self.send(403, json.dumps({"error": "forbidden"}))
		url = urllib.parse.urlparse(self.path)
		m = re.fullmatch(r"/api/(\w+)", url.path)
		if not m:
			return self.send(404, json.dumps({"error": "not found"}))
		n = int(self.headers.get("Content-Length") or 0)
		try:
			payload = json.loads(self.rfile.read(n) or b"{}")
		except ValueError:
			return self.send(400, json.dumps({"error": "bad json"}))
		if m.group(1) == "quit":
			self.send(200, json.dumps({"message": "bye"}))
			threading.Thread(target=self.server.shutdown, daemon=True).start()
			return
		act = ACTIONS.get(m.group(1))
		if not act:
			return self.send(404, json.dumps({"error": "unknown action"}))
		try:
			return self.send(200, json.dumps(act(payload)))
		except Exception as e:  # every error goes back to the UI as a message
			if not isinstance(e, (RemoteError, RuntimeError, ValueError, KeyError)):
				traceback.print_exc()
			return self.send(200, json.dumps({"error": privacy_hint(e)}))


def code_version():
	"""Fingerprint of this app's files, so a rebuilt app replaces a still-running older copy."""
	h = hashlib.md5()
	here = os.path.dirname(os.path.abspath(__file__))
	for f in ("emsphinx_remote.py", "ui.html", "osc2ang.py"):
		try:
			with open(os.path.join(here, f), "rb") as fh:
				h.update(fh.read())
		except OSError:
			pass
	return h.hexdigest()[:12]


def main():
	ap = argparse.ArgumentParser(description=APP_NAME)
	ap.add_argument("--port", type=int, default=0, help="port (default: any free port)")
	ap.add_argument("--no-browser", action="store_true", help="don't open the browser")
	args = ap.parse_args()

	# one instance: if a previous one is still running, just reopen its window
	state = os.path.join(config_dir(), "running.json")
	try:
		with open(state) as f:
			old = json.load(f)
		import urllib.request
		urllib.request.urlopen("http://127.0.0.1:%d/" % old["port"], timeout=1)
	except Exception as e:
		old = None if not hasattr(e, "code") else old  # HTTP 403 means it is alive
	code = code_version()
	if old and old.get("code") != code:  # an older copy of the app is still running: replace it
		import urllib.request
		try:
			tok = urllib.parse.parse_qs(urllib.parse.urlparse(old["url"]).query)["token"][0]
			req = urllib.request.Request("http://127.0.0.1:%d/api/quit" % old["port"], data=b"{}", method="POST",
										 headers={"X-Token": tok, "Content-Type": "application/json"})
			urllib.request.urlopen(req, timeout=3)
		except Exception:
			pass
		for _ in range(50):  # wait until it has stopped listening
			try:
				urllib.request.urlopen("http://127.0.0.1:%d/" % old["port"], timeout=0.5)
			except urllib.error.HTTPError:
				time.sleep(0.1)
				continue
			except Exception:
				break
		old = None
	if old and not args.no_browser:
		webbrowser.open(old["url"])
		return

	srv = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
	url = "http://127.0.0.1:%d/?token=%s" % (srv.server_address[1], TOKEN)
	with open(state, "w") as f:
		json.dump({"port": srv.server_address[1], "url": url, "pid": os.getpid(), "code": code}, f)
	os.chmod(state, 0o600)
	print(APP_NAME, "running at", url, flush=True)
	if not args.no_browser:
		webbrowser.open(url)
	try:
		srv.serve_forever()
	except KeyboardInterrupt:
		pass
	finally:
		try:  # only if a newer copy hasn't taken over the state file
			if load_json("running.json", {}).get("pid") == os.getpid():
				os.remove(state)
		except OSError:
			pass


if __name__ == "__main__":
	main()
