#!/bin/bash
# Runs inside a container of the base image, with the folder holding SRIM-2013-Std.zip mounted on /dl.
# Unpacks SRIM in ~/srim and installs the Visual Basic 5 runtime and controls that come with it.
# SRIM-2013-Std.zip is distributed by its authors at http://www.srim.org (J. F. Ziegler); it is not part of
# this repository.
set -e
mkdir -p ~/srim && cd ~/srim && (unzip -q -o /dl/SRIM-2013-Std.zip || true)
Xvfb :99 -screen 0 1024x768x24 -nolisten tcp >/tmp/xvfb.log 2>&1 &
sleep 2
mkdir -p /tmp/vb5 && cd /tmp/vb5 && cabextract -q ~/srim/SRIM-Setup/MSVBvm50.exe
SYS=~/.wine/drive_c/windows/system32
wineboot -i >/dev/null 2>&1 || true
cp /tmp/vb5/[Mm][Ss][Vv][Bb][Vv][Mm]50.[Dd][Ll][Ll] $SYS/msvbvm50.dll
cd ~/srim/SRIM-Setup
for f in ComCtl32.ocx ComDlg32.ocx MSFlxGrd.ocx RichTx32.ocx TabCtl32.ocx; do cp "$f" $SYS/; done
cd $SYS
# Under emulation on an ARM machine the registration of ComDlg32.ocx and TabCtl32.ocx failed; TRIM.exe and
# SRModule.exe ran in batch mode without them.
for f in msvbvm50.dll ComCtl32.ocx ComDlg32.ocx MSFlxGrd.ocx RichTx32.ocx TabCtl32.ocx; do
  wine regsvr32 /s "$f" && echo "registered $f" || echo "not registered: $f"
done
mkdir -p ~/.wine/drive_c/windows/Fonts && cp ~/srim/SRIM-Setup/Linedraw.ttf ~/.wine/drive_c/windows/Fonts/
