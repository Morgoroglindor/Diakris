; Inno Setup script - builds LCViewer_Setup.exe (a normal Windows installer wizard).
; Compiled by BUILD_INSTALLER.bat after PyInstaller has produced dist\LCViewer\.
#define AppName "LC viewer and Method advisor"
; the version comes from version.py (BUILD_INSTALLER.bat passes /DAppVersion=...); this is only the fallback
#ifndef AppVersion
#define AppVersion "1.4.1"
#endif
#define AppExe "LCViewer.exe"

[Setup]
AppId={{3E7B9A52-6C1D-4F8E-A2B4-7D9C5E1F0A63}
AppName={#AppName}
AppVersion={#AppVersion}
DefaultDirName={autopf}\LCViewer
DefaultGroupName=LC viewer
UninstallDisplayIcon={app}\{#AppExe}
SetupIconFile=lcviewer.ico
OutputDir=installer_output
OutputBaseFilename=LCViewer_Setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
ArchitecturesInstallIn64BitMode=x64compatible
; installs for the current user without asking for an administrator password (the user can still choose "all users")
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
DisableProgramGroupPage=yes
ChangesAssociations=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
#ifndef NOPT
Name: "ptbr"; MessagesFile: "compiler:Languages\BrazilianPortuguese.isl"
#endif

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"
Name: "advisoricon"; Description: "Desktop shortcut for the Method advisor"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked
Name: "assoc"; Description: "Open Shimadzu .lcd files with LC viewer when double-clicked"; GroupDescription: "File types:"

[Files]
Source: "dist\LCViewer\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "README.txt"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\LC viewer"; Filename: "{app}\{#AppExe}"
Name: "{autoprograms}\Method advisor"; Filename: "{app}\{#AppExe}"; Parameters: "--advisor"
Name: "{autodesktop}\LC viewer"; Filename: "{app}\{#AppExe}"; Tasks: desktopicon
Name: "{autodesktop}\Method advisor"; Filename: "{app}\{#AppExe}"; Parameters: "--advisor"; Tasks: advisoricon

[Registry]
Root: HKA; Subkey: "Software\Classes\.lcd\OpenWithProgids"; ValueType: string; ValueName: "LCViewer.lcd"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\LCViewer.lcd"; ValueType: string; ValueData: "Shimadzu LabSolutions data file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\LCViewer.lcd\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\LCViewer.lcd\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc

; "Open in LC viewer" on the lab notebook's pages (lcviewer://open?server=…&dataset=…)
Root: HKA; Subkey: "Software\Classes\lcviewer"; ValueType: string; ValueData: "URL:LC viewer (lab notebook)"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\lcviewer"; ValueType: string; ValueName: "URL Protocol"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\lcviewer\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"
Root: HKA; Subkey: "Software\Classes\lcviewer\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""

[Run]
Filename: "{app}\{#AppExe}"; Description: "Start LC viewer now"; Flags: nowait postinstall skipifsilent
