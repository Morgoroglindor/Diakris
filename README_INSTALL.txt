HOW TO GET THE PROGRAMS (no commands needed)
=============================================

A. Making the installer (once, on one Windows PC with internet)
   1. Unzip this folder anywhere (e.g. Documents).
   2. Double-click  BUILD_INSTALLER.bat
      - It looks for Python on the computer; if it is missing it installs Python 3.13 by itself.
      - It looks for Inno Setup (the tool that makes installers); if missing it installs it too.
      - It builds the programs and creates   installer_output\LCViewer_Setup.exe
      Takes 10-20 minutes the first time. If Windows asks for permission, accept.

B. Installing (on any Windows PC - no Python needed there)
   1. Double-click  LCViewer_Setup.exe  and follow the wizard (Next, Next, Install).
      It installs for your user only, so no administrator password is needed.
      You can tick: desktop shortcut, Method advisor shortcut, "open .lcd files with LC viewer".
   2. Start "LC viewer" or "Method advisor" from the Start menu or the desktop.
   3. Uninstall like any program: Settings > Apps > LC viewer and Method advisor.

   If Windows shows "Windows protected your PC" (the installer is not digitally signed):
   click "More info", then "Run anyway".

Notes
   - Light / dark appearance: View > Theme (light, dark or follow Windows).
   - Your saved style is kept in  %APPDATA%\LCViewer  and survives updates.
   - To update: build a new installer from the new folder and run it; it replaces the old version.
