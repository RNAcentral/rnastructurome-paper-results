#!/usr/bin/env bash
# Real pipeline outputs for human 7SL RNA (00063, HEK293 DMS in vivo) used in Supplementary Fig. S1b: IGV snapshot of the transcript-coordinate tracks and the R2DT and ViennaRNA SVGs rasterised
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
R=$HERE/../../data/release28/rnastruct00063
E=URS000024083D_9606.831468
CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
IGV=/Applications/IGV_2.19.7.app/Contents
cd "$HERE"
# the record's sequence as a one-sequence genome, so IGV shows the pipeline's transcript-coordinate BigWigs and .bp unchanged
awk -F'\t' -v e=$E '$1=="SEQUENCE"{gsub("U","T",$2); print ">" e; print $2}' "$R/fold/HEK293/rdat/$E.rdat" > 7SL_record.fa
rm -f 7SL_record.fa.fai
for k in r2dt viennarna; do
  svg="$R/fold/HEK293/structures/$k/$E.svg"
  w=$(grep -o 'width="[0-9.]*"' "$svg" | head -1 | grep -o '[0-9.]*'); h=$(grep -o 'height="[0-9.]*"' "$svg" | head -1 | grep -o '[0-9.]*')
  "$CHROME" --headless --disable-gpu --hide-scrollbars --screenshot="$HERE/${k}_7SL.png" --window-size=${w%.*},${h%.*} --force-device-scale-factor=8 "$svg" 2>/dev/null
done
cat > igv_batch.txt <<B
new
genome $HERE/7SL_record.fa
load $R/norm/transcript_bw/HEK293_reactivity_transcript.bw
load $R/fold/shannon_transcript_bw/HEK293_shannon_transcript.bw
load $R/fold/transcript_bp/HEK293_transcript.bp
goto $E:1-298
setTrackHeight 70 HEK293_reactivity_transcript.bw
setTrackHeight 45 HEK293_shannon_transcript.bw
setTrackHeight 175 HEK293_transcript.bp
setColor 42,120,214 HEK293_reactivity_transcript.bw
setColor 60,60,60 HEK293_shannon_transcript.bw
setDataRange 0,4 HEK293_reactivity_transcript.bw
maxPanelHeight 330
snapshotDirectory $HERE
snapshot igv_7SL.png
exit
B
# IGV batch mode rewrites ~/igv/prefs.properties, so keep a copy and restore it
cp ~/igv/prefs.properties prefs.properties.bak
(cd $IGV/Java && $IGV/jdk-21/bin/java -Xmx4g @igv.args --module-path=lib --module=org.igv/org.broad.igv.ui.Main -b "$HERE/igv_batch.txt") > igv.log 2>&1 || true
cp prefs.properties.bak ~/igv/prefs.properties && rm prefs.properties.bak
