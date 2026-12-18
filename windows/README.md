# EMSphInx Remote: Windows edition

The same app as in [`../mac`](../mac/README.md) (log in to Kamiak, upload patterns, submit GPU jobs,
watch them, download results), running on a Windows 10/11 PC. The page opens in your browser;
the server only listens on 127.0.0.1.

## Install (once)

1. **Python 3** from <https://www.python.org/downloads/windows/>. Tick *Add python.exe to PATH*.
2. **OpenSSH client.** Built into Windows 10/11. Check in PowerShell: `ssh -V`. If it's missing:
   Settings > System > Optional features > Add *OpenSSH Client*.
3. **opkssh** (WSU Okta login): in the app's Connection tab click **Check / install opkssh**. It downloads
   `opkssh.exe` into your user folder if it's missing and writes WSU's Kamiak login settings to
   `%USERPROFILE%\.opk\config.yml` (the same settings as WSU's `install_opkssh_config_windows.bat`;
   **Use WSU Kamiak settings** writes them on their own). WSU's own way also works: `winget install openpubkey.opkssh`.
4. **Get this repository** and make shortcuts:

   ```bash
   git clone -b windows-edition https://github.com/jvdm022/emsphinxcuda.git %USERPROFILE%\EMSphInx-win
   ```

   ```bash
   powershell -ExecutionPolicy Bypass -File %USERPROFILE%\EMSphInx-win\windows\make_shortcut.ps1
   ```

Start it from the **EMSphInx Remote** shortcut (or double-click `EMSphInx Remote.bat`).
Usage is the same as on the Mac (see the Mac README's *First run*).

## Differences from the Mac version

- **No shared ssh connection.** Windows' OpenSSH can't share one connection between commands, so each
  command connects on its own. That's seamless with opkssh (its key is reused for 24 h). Without opkssh
  you need an ssh key (`ssh-keygen`, then add it to `~/.ssh/authorized_keys` on the cluster): a
  password login typed in the console window can't be reused by the app.
- **File pickers** are the standard Windows Open / Browse dialogs.
- Settings and job list live in `%APPDATA%\EMSphInx Remote`.
- Downloads go to `%USERPROFILE%\Downloads\EMSphInx\<job>-<id>\`, which opens in Explorer when done.
- The PC is kept awake during uploads.

## Batch jobs and preview

- **Batch:** in *1. Scan files*, open **Batch** and add more pattern files (or a whole folder). Each scan
  becomes its own job with the same material, indexing and resource settings; pattern size, pattern
  center and scan size come from each scan's own `.ang`.
- **Preview:** below the indexing settings, an IPF-Z map or phase map from the `.ang` and the pattern at the
  clicked point, raw and with the chosen processing (NPAR / NLPAR, circular mask, Gaussian background,
  AHE contrast regions). It updates as you change them. Each phase is colored with its own symmetry from
  the `.ang` header, using the standard IPF keys: cubic 001 red / 101 green / 111 blue, hexagonal
  0001 red / 2-1-10 green / 10-10 blue (crystal x along a1). It reads EDAX `.up1` / `.up2` files on your
  computer, binned to at most 160 px for speed.
- **OIM .osc files:** if a scan has an `.osc` instead of an `.ang`, the app converts it to an `.ang` next to it (or choose the `.osc` as the scan file).
- **Dual phase (e.g. FCC + HCP):** select one master pattern per phase, all with the same kV and tilt.

## Patterns as image files

A scan can also come as a folder of images, one per pattern, named `<scan>_x#y#.jpg` (x, y: column and
row, or the position in microns). Put the folder next to the scan file with the same name
(`scan.osc` / `scan.ang` and `scan\`) and choose the scan file, or pick the folder with **Folder…**.

- For the upload the app packs the images, in scan order, into one `.tar` (in `%APPDATA%\EMSphInx Remote\packed`,
  deleted once uploaded): one large file uploads over the parallel connections and resumes, where 100 000 small
  files would crawl. JPGs are also much smaller than the `.up1`.
- The indexing job turns the `.tar` into `<scan>.up1` (`JpgToUp1`, a few seconds to a minute on the GPU node's
  cores) before indexing, then deletes the `.tar`. Resubmitting reuses the `.up1`.
- Scan points without an image are indexed as blank patterns.
- The cluster needs `JpgToUp1`: run **Install & update → Update & build** once.
- The pattern preview of an image folder needs Pillow on this computer: `py -m pip install pillow`.
