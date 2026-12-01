; Inno Setup script - builds Diakris_Setup.exe (a normal Windows installer wizard).
; Compiled by BUILD_INSTALLER.bat after PyInstaller has produced dist\Diakris\.
; Diakris was called "LC viewer" up to 1.4.1: the AppId is unchanged, so this installer upgrades an LC viewer installation
; (in its folder), removes its old shortcuts and file-type entry, and the program copies its settings on the first start.
#define AppName "Diakris"
; the version comes from version.py (BUILD_INSTALLER.bat passes /DAppVersion=...); this is only the fallback
#ifndef AppVersion
#define AppVersion "1.7.0"
#endif
#define AppExe "Diakris.exe"

[Setup]
AppId={{3E7B9A52-6C1D-4F8E-A2B4-7D9C5E1F0A63}
AppName={#AppName}
AppVersion={#AppVersion}
DefaultDirName={autopf}\Diakris
DefaultGroupName=Diakris
UninstallDisplayIcon={app}\{#AppExe}
SetupIconFile=diakris.ico
OutputDir=installer_output
OutputBaseFilename=Diakris_Setup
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
Name: "advisoricon"; Description: "Desktop shortcut for Pythia (method advisor)"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked
Name: "assoc"; Description: "Open Shimadzu .lcd files with Diakris when double-clicked"; GroupDescription: "File types:"

[InstallDelete]
; what LC viewer (the former name) left behind
Type: files; Name: "{app}\LCViewer.exe"
Type: files; Name: "{autoprograms}\LC viewer.lnk"
Type: files; Name: "{autodesktop}\LC viewer.lnk"
; shortcuts of the method advisor before it was called Pythia
Type: files; Name: "{autoprograms}\Method advisor.lnk"
Type: files; Name: "{autodesktop}\Method advisor.lnk"

[Files]
Source: "dist\Diakris\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion
Source: "README.txt"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\Diakris"; Filename: "{app}\{#AppExe}"; AppUserModelID: "Diakris.Diakris"
Name: "{autoprograms}\Pythia"; Filename: "{app}\{#AppExe}"; Parameters: "--advisor"; IconFilename: "{app}\_internal\pythia.ico"; AppUserModelID: "Diakris.Pythia"
Name: "{autodesktop}\Diakris"; Filename: "{app}\{#AppExe}"; Tasks: desktopicon; AppUserModelID: "Diakris.Diakris"
Name: "{autodesktop}\Pythia"; Filename: "{app}\{#AppExe}"; Parameters: "--advisor"; IconFilename: "{app}\_internal\pythia.ico"; AppUserModelID: "Diakris.Pythia"; Tasks: advisoricon

[Registry]
; the former name's file-type entry
Root: HKA; Subkey: "Software\Classes\.lcd\OpenWithProgids"; ValueType: none; ValueName: "LCViewer.lcd"; Flags: deletevalue
Root: HKA; Subkey: "Software\Classes\LCViewer.lcd"; ValueType: none; Flags: deletekey

Root: HKA; Subkey: "Software\Classes\.lcd\OpenWithProgids"; ValueType: string; ValueName: "Diakris.lcd"; ValueData: ""; Flags: uninsdeletevalue; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Diakris.lcd"; ValueType: string; ValueData: "Shimadzu LabSolutions data file"; Flags: uninsdeletekey; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Diakris.lcd\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"; Tasks: assoc
Root: HKA; Subkey: "Software\Classes\Diakris.lcd\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""; Tasks: assoc

; Diakris sessions (.dks) open in Diakris
Root: HKA; Subkey: "Software\Classes\.dks"; ValueType: string; ValueData: "Diakris.session"; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\Diakris.session"; ValueType: string; ValueData: "Diakris session"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\Diakris.session\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"
Root: HKA; Subkey: "Software\Classes\Diakris.session\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""

; "Open in Diakris" on the lab notebook's pages. The link scheme keeps its old name, lcviewer://open?server=…&dataset=…,
; because the lab notebook, Xpectra and Kekulex use it.
Root: HKA; Subkey: "Software\Classes\lcviewer"; ValueType: string; ValueData: "URL:Diakris (lab notebook)"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\lcviewer"; ValueType: string; ValueName: "URL Protocol"; ValueData: ""
Root: HKA; Subkey: "Software\Classes\lcviewer\DefaultIcon"; ValueType: string; ValueData: "{app}\{#AppExe},0"
Root: HKA; Subkey: "Software\Classes\lcviewer\shell\open\command"; ValueType: string; ValueData: """{app}\{#AppExe}"" ""%1"""

[Run]
Filename: "{app}\{#AppExe}"; Description: "Start Diakris now"; Flags: nowait postinstall skipifsilent
