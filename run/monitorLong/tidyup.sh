#!/bin/sh

# parameters for tidying up
yearFrom=$1
yearTo=$2
version=$3
homeDir=$4

# Get parameters as specified in setUpData.dat file

pointsPerYear=5840
freq=7d
cleanFiles=1

model=$(basename "$PWD")
id=${model: -4}
echo "Tidying up year: $1 to $2 for $model"

# Specify directory for copying files to central area
baseDir="/gpfs/afm/greenocean/software/runs/NEMO5/"

# Make directory for run in central area
if [ ! -d $baseDir$model ] && [ $cleanFiles == 1 ]; then
	echo "creating directory"
	mkdir $baseDir$model
fi

echo "Running breakdown and creating maps"
# Run the breakdown and create FERRET maps
for (( y=$yearFrom; y<=$yearTo; y++ )); do

	# Python based totalling
	./breakdown.py breakdown_parms ${y} ${y}

	# Run script to generate annual plots
	./monitor.py $model $homeDir

	if [ $cleanFiles == 1 ]; then

		# Process model outputs
		echo "Copying output $y to central location"
		cp ORCA2_${freq}_${y}0101_${y}1231_grid_T.nc $baseDir$model
		cp ORCA2_${freq}_${y}0101_${y}1231_diad_T.nc $baseDir$model
		cp ORCA2_${freq}_${y}0101_${y}1231_ptrc_T.nc $baseDir$model
		cp ORCA2_${freq}_${y}0101_${y}1231_icemod.nc $baseDir$model
		cp ORCA2_${freq}_${y}0101_${y}1231_grid_V.nc $baseDir$model

		echo "Copying setup files to central location"
		cp namelist* $baseDir$model
		cp *xml $baseDir$model
		cp setUpData*dat $baseDir$model
		cp ocean.output $baseDir$model
		cp opa $baseDir$model

		echo "Deleting local data if it exists centrally"
		if [[ -f $baseDir$model/ORCA2_${freq}_${y}0101_${y}1231_grid_T.nc || $keepGrid_T -eq 0 ]]; then rm -f ORCA2_${freq}_${y}0101_${y}1231_grid_T.nc; fi
		if [[ -f $baseDir$model/ORCA2_${freq}_${y}0101_${y}1231_diad_T.nc || $keepDiad -eq 0 ]];   then rm -f ORCA2_${freq}_${y}0101_${y}1231_diad_T.nc; fi
		if [[ -f $baseDir$model/ORCA2_${freq}_${y}0101_${y}1231_ptrc_T.nc || $keepPtrc -eq 0 ]];   then rm -f ORCA2_${freq}_${y}0101_${y}1231_ptrc_T.nc; fi
		if [[ -f $baseDir$model/ORCA2_${freq}_${y}0101_${y}1231_icemod.nc || $keepIce -eq 0 ]];    then rm -f ORCA2_${freq}_${y}0101_${y}1231_icemod.nc; fi
		if [[ -f $baseDir$model/ORCA2_${freq}_${y}0101_${y}1231_grid_V.nc || $keepGrid_V -eq 0 ]]; then rm -f ORCA2_${freq}_${y}0101_${y}1231_grid_V.nc; fi

		ln -s ${baseDir}${model}/ORCA2_${freq}_${y}0101_${y}1231_grid_T.nc
		ln -s ${baseDir}${model}/ORCA2_${freq}_${y}0101_${y}1231_diad_T.nc
		ln -s ${baseDir}${model}/ORCA2_${freq}_${y}0101_${y}1231_ptrc_T.nc
		ln -s ${baseDir}${model}/ORCA2_${freq}_${y}0101_${y}1231_icemod.nc
		ln -s ${baseDir}${model}/ORCA2_${freq}_${y}0101_${y}1231_grid_V.nc

		# Process restarts files
		yr=$yearStart
		since=$(( y-yr ))

		## this is concerned with the previous year's restart files
		points=$(( pointsPerYear * since ))
		printf -v timestep "%08d" $points

		echo $points $timestep $since
		echo "Copying restart $y to central location"

		cp ORCA2_*${timestep}_restart_*.nc $baseDir$model
		rm -f ORCA2_*${timestep}_restart_*.nc
		ls -1 ${baseDir}${model}/ORCA2_*${timestep}_restart_*.nc | awk '{print "ln -s "$1 }' | bash
	fi
done

# Commands to execute at the end of the simulation (final year only)
if [[ $yearTo -eq $yearEnd ]]; then

	# copy all breakdown files to base model directory
	if [ $cleanFiles == 1 ]; then
		echo "Copying breakdown files to central location"
		cp breakdown* $baseDir$model
	fi

	# Run script to create FERRET maps
	./annualMaps.sh $model $yearEnd $homeDir

	# Run script to generate weekly plots
	./weekly.py $model $homeDir

	# Run script to generate html file
	./createHTML.sh $homeDir
fi
