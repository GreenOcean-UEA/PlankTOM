#!/bin/sh

module add ferret/7.6.0
module add ImageMagick

run=$1
year=$2
baseDir=$3

monitor="monitor/"
saveDir="${baseDir}${monitor}${run}/"

if [ ! -d $saveDir ]; then
	mkdir $saveDir
fi

# Create FERRET maps
echo "ferret -gif -script maps.jnl" $baseDir $run $year | bash
echo "ferret -gif -script mapsPFT.jnl" $baseDir $run $year | bash

# Apply crop to images
vars=("bac" "cflx" "coc" "cru" "dia" "dpco2" "export" "fer" "fix" "gel" "ice" "mes" "mix" "mld" "no3" "o2" "pha" "pic" "po4" "ppint" "pro" "pte" "salin" "silica" "snow" "snowpre" "tchl" "temp")

for i in ${!vars[@]}; do
	FILE=${run}_${year}_${vars[$i]}.gif

	if [ -f $FILE ]; then
		magick $FILE -crop 750x580+18+82 ${FILE::-4}.png
	fi
done

# Delete old .gif files
rm ${run}_${year}_*.gif

# Move files to save directory
mv *.png ${saveDir}
