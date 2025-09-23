#!/bin/sh

# parameters for tidying up
yearFrom=$1
yearTo=$2
version=$3
homeDir=$4

# Get parameters as specified in setUpData.dat file

pointsPerYear=5840
freq=7d

model=$(basename "$PWD")
id=${model: -4}
echo "Tidying up year: $1 to $2 for $model"

# Specify directory for copying files to central area
#baseDir="/gpfs/afm/greenocean/software/runs/NEMO_V5/"

# Make directory for run in central area
#if [ ! -d $baseDir$model ]; then
#	echo "creating directory"
#	mkdir $baseDir$model
#fi

echo "Running breakdown and creating maps"
# Run the breakdown and create FERRET maps
for (( y=$yearFrom; y<=$yearTo; y++ )); do

	# Python based totalling
	./breakdown.py breakdown_parms ${y} ${y}

	# Run script to create FERRET maps
	./annualMaps.sh $model ${y} $homeDir
	
done

# Commands to execute at the end of the simulation (final year only)
if [[ $yearTo -eq $yearEnd ]]; then

	# Run script to generate weekly plots
	./weekly.py $model $homeDir

	# Run script to generate html file
	echo "creating HTML file"
	./createHTML.sh $homeDir
fi
