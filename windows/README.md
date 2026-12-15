# EMSphInx Remote: Windows edition

The same app as in [`../mac`](../mac/README.md) (log in to Kamiak, upload patterns, submit GPU jobs,
watch them, download results), running on a Windows 10/11 PC. The page opens in your browser;
the server only listens on 127.0.0.1.

## Install (once)

1. **Python 3** from <https://www.python.org/downloads/windows/>. Tick *Add python.exe to PATH*.
2. **OpenSSH client.** Built into Windows 10/11. Check in PowerShell: `ssh -V`. If it's missing:
   Settings > System > Optional features > Add *OpenSSH Client*.
3. **opkssh** (WSU Okta login): click **Check / install opkssh** on the app's Connection tab, or download `opkssh-windows-amd64.exe` from the opkssh releases page,
   rename it to `opkssh.exe` and put it in your user folder. The `kamiak` provider settings come from
   WSU (their opkssh instructions for Windows, or ask CIRC).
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
