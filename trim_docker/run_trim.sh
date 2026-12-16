#!/bin/bash
# Runs inside the container: one TRIM batch job. Input /out/TRIM.IN, outputs copied back to /out.
rm -f /tmp/.X99-lock
Xvfb :99 -screen 0 1024x768x24 -nolisten tcp >/tmp/xvfb.log 2>&1 &     # TRIM opens windows: give it a virtual display
sleep 2
cd ~/srim
cp /out/TRIM.IN TRIM.IN
printf "1\r\n\r\n" > TRIMAUTO          # 1 = batch mode: TRIM reads TRIM.IN, runs and exits without questions
date +%s > /out/start_time
wine TRIM.exe > /out/wine.log 2>&1
echo "rc=$?" > /out/done
cp -f "SRIM Outputs"/*.txt /out/ 2>/dev/null       # RANGE_3D.txt, EXYZ.txt, COLLISON.txt
cp -f TDATA.txt RANGE.txt /out/ 2>/dev/null
date +%s > /out/end_time
