# EMSphInx Remote: a Mac app for GPU indexing on the cluster

A small app that runs on your Mac and does the terminal work for you. It:

- logs in to Kamiak,
- uploads your `.up1`/`.up2` and `.ang` files,
- writes the namelist,
- submits the GPU job to `camas`,
- shows the job's progress and log,
- downloads the results (`.ang`, `.h5`, IPF and quality maps).

It also installs, updates and rebuilds EMSphInx on the cluster, and can run the regression tests.

Everything on the cluster happens over ordinary `ssh`/`scp`. The app is a local web page that opens in your browser. Only your Mac can reach it: it listens on 127.0.0.1 and needs a random token.

## Install (once)

1. **python3.** Open Terminal and run `python3 --version`. If macOS offers to install the developer tools, accept, or run:

   ```bash
   xcode-select --install
   ```

2. **opkssh**, for the WSU login. Run WSU's script (`install_opkssh_mac_or_linux.sh`) once. It installs `opkssh` and sets up the `kamiak` provider.

3. **Get this folder onto your Mac** and build the app:

   ```bash
   git clone -b claude/great-goldberg-etnn26 https://github.com/jvdm022/emsphinxcuda.git ~/EMSphInx-mac
   ```

   ```bash
   cd ~/EMSphInx-mac/mac && ./make_app.sh
   ```

   This creates `~/Applications/EMSphInx Remote.app`. Drag it to the Dock if you like. The first time, macOS may say it is from an unidentified developer: right-click the app, choose **Open**, then **Open** again.

## First run

1. **Connection** tab:
   - Fill in your WSU user name. The host is `kamiak.wsu.edu`.
   - Click **Log in**. This runs `opkssh login kamiak` and opens the WSU/Okta page in your browser.
   - When it says *Connected*, you are logged in for 24 hours. After that, click **Log in** again.
2. **Install & update** tab:
   - Click **Install (first time)**, or later **Update & build**. This clones or pulls EMSphInx into `~/EMSphInx` on Kamiak and builds it in a short job on a camas GPU node (Kamiak only offers the CUDA modules on the GPU nodes).
   - Optionally, click **Run regression tests (GPU)**. This needs a camas GPU for a few minutes.
3. **New indexing job** tab:
   - Choose your pattern file. The `.ang` next to it is found automatically. If there is only an OIM
     `.osc`, the app converts it to an `.ang` with the same name, in the same folder.
   - Check the geometry: pattern size, scan size and pattern center are read from the files. The camera tilt is not stored in the `.ang`, so check it.
   - Tick a material (searched in the bundled SHT database) and click **Upload & submit**.
   - Use **Quick test (50 × 50 region)** first to check the settings in a few seconds.
4. **Jobs** tab:
   - Watch the status.
   - **Open** a job to see its log or IPF map, or to download the results. Downloads go to `~/Downloads/EMSphInx/<job>-<id>/`.

Where files go on Kamiak:

- **Uploads** (patterns and `.ang`) go to a scratch workspace, which the app creates with Kamiak's
  `mkworkspace` and reuses for about 12 days. Kamiak deletes workspaces after 2 weeks, so the large
  pattern files don't count against your home quota.
- **Results** (`.ang`, `.h5`, maps), logs and namelists go to `~/emsphinx-scans/<job name>/` in your
  home folder, and they stay there.

Re-submitting with the same name skips files that are already in the workspace. Files uploaded
to `~/emsphinx-scans` by older versions of the app are moved to scratch instead of being uploaded
again. They're copied instead while a queued or running job still uses them. After a workspace
expires, the next submit uploads the patterns again.

Change these on the Connection tab:

- **Scratch for uploads:** a folder of your own, for example lab storage, or `none` to keep
  everything in the results folder.
- **Results folder.**

## Settings and files

- Settings, the job list and the material cache are kept in `~/Library/Application Support/EMSphInx Remote/`.
- The log is `~/Library/Logs/EMSphInx Remote.log`.
- All cluster paths, module names, partitions and the Slurm account can be changed in the Connection tab.

## Without the app

The same thing can be run from Terminal, without building the app:

```bash
python3 mac/emsphinx_remote.py
```

It also runs on Linux. With host `local` it drives a Slurm cluster from a login node itself.

## OIM .osc files

`osc2ang.py` converts an OIM `.osc` scan to `.ang`. It is a standard-library port of
`tools/osc2ang.py` from the DI-CUDA repository, which matched OIM's own `.ang` export on two
real scans, and it writes the same bytes as that converter. The `.osc` format is not published.
If a scan doesn't convert, export an `.ang` from OIM instead. To convert on the command line:

```bash
python3 mac/osc2ang.py scan.osc scan.ang
```
