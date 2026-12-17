#!/bin/bash
# Build "EMSphInx Remote.app" (double-click to start) from this folder.
#
#   ./make_app.sh                 # creates ~/Applications/EMSphInx Remote.app
#   ./make_app.sh /Applications   # or somewhere else
#
# Requirements on the Mac: python3 (the one from Apple's Command Line Tools is enough:
# run "xcode-select --install" if python3 is missing) and, for WSU Kamiak, opkssh.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEST="${1:-$HOME/Applications}"
APP="$DEST/EMSphInx Remote.app"

mkdir -p "$DEST"
# close a running copy before replacing it (otherwise macOS reports the old one as "not open anymore")
pkill -f "EMSphInx Remote.app/Contents/Resources/emsphinx_remote.py" 2>/dev/null && sleep 1 || true
rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
cp "$HERE/emsphinx_remote.py" "$HERE/preview.py" "$HERE/jpgscan.py" "$HERE/ui.html" "$HERE/osc2ang.py" "$APP/Contents/Resources/"
[[ -f "$HERE/../icons/sphinx.icns" ]] && cp "$HERE/../icons/sphinx.icns" "$APP/Contents/Resources/AppIcon.icns"

cat > "$APP/Contents/Info.plist" <<'PLIST'
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
	<key>CFBundleName</key><string>EMSphInx Remote</string>
	<key>CFBundleDisplayName</key><string>EMSphInx Remote</string>
	<key>CFBundleIdentifier</key><string>org.emsphinx.remote</string>
	<key>CFBundleVersion</key><string>1.0</string>
	<key>CFBundleShortVersionString</key><string>1.0</string>
	<key>CFBundlePackageType</key><string>APPL</string>
	<key>CFBundleExecutable</key><string>EMSphInx Remote</string>
	<key>CFBundleIconFile</key><string>AppIcon</string>
	<key>LSMinimumSystemVersion</key><string>11.0</string>
	<key>NSHighResolutionCapable</key><true/>
	<!-- the window is a browser page: no Dock icon for the background server -->
	<key>LSUIElement</key><true/>
</dict>
</plist>
PLIST

cat > "$APP/Contents/MacOS/EMSphInx Remote" <<'LAUNCH'
#!/bin/bash
# apps started from Finder get a minimal PATH: add the usual tool locations
export PATH="/usr/local/bin:/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin:$PATH"
RES="$(cd "$(dirname "$0")/../Resources" && pwd)"
LOG="$HOME/Library/Logs/EMSphInx Remote.log"
PY="$(command -v python3 || true)"
if [[ -z "$PY" ]]; then
	osascript -e 'display alert "EMSphInx Remote needs Python 3" message "Open Terminal and run:  xcode-select --install   then start EMSphInx Remote again."'
	exit 1
fi
# run the server in the background and return at once: it opens the page in the browser and keeps
# running until "Quit app" (opening the app again just reopens the page)
nohup "$PY" "$RES/emsphinx_remote.py" >> "$LOG" 2>&1 < /dev/null &
disown
exit 0
LAUNCH
chmod +x "$APP/Contents/MacOS/EMSphInx Remote"
xattr -cr "$APP" 2>/dev/null || true

echo "created: $APP"
echo "start it from Finder / Launchpad, or: open \"$APP\""
