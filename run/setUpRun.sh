#!/bin/sh 

date
echo "To use: setUpRun <setUpData.dat> <Full Run ID>"

if [ "$#" -ne 2 ]; then
	exit 1
fi

# Input variables read from command line
setUpDatafile=$1
id=$2

# ----- Meta variables -----
version=$(echo $id | awk -F'_' '{print $1}')
initials=$(echo $id | awk -F'_' '{print $2}')
simulation=$(echo $id | awk -F'_' '{print $3}')

echo "Setting up:                  " $version $initials $simulation
echo "Reading run parameters from: " $setUpDatafile

# ----- Read setup data -----
dataFileFullPath=$(pwd)"/"$setUpDatafile

while IFS= read -r line; do
	if [ ! ${line:0:1} == "#" ]; then

		# Pre-link processing
		name=$(echo $line | awk -F':' '{print $1}')
		val=$(echo $line | awk -F':' '{print $2}')
        
		if [[ $name != *"."* && $name != "namelist"* && $name != "breakdown_parms" ]]; then
			if [[ $name == "model" ]]; then Model=$val; fi
			if [[ $name == "yearStart" ]]; then yearStart=$val; fi
			if [[ $name == "yearEnd" ]]; then yearEnd=$val; fi
			if [[ $name == "CO2" ]]; then CO2=$val; fi
			if [[ $name == "type" ]]; then type=$val; fi
			if [[ $name == "forcing" ]]; then forcing=$val; fi
			if [[ $name == "basedir" ]]; then basedir=$val; fi
			if [[ $name == "compilerKey" ]]; then compKey=$val; fi
			if [[ $name == "EMPaveFile" ]]; then EMPaveFile=$val; fi	
		fi
	fi
done < $dataFileFullPath

prevYear=$(( $yearStart-1 ))

# ----- Move to or create model directory -----
# Adjust for a possible ~ expansion problem
if [ ${basedir:0:1} == "~" ]; then 
	homearea=$(readlink -f ~)
	basedir=$homearea${basedir:1:${#basedir}-1}
fi

modelDir=$basedir$id
if [ -d $modelDir ]; then
	echo ""
	read -p ">> Model directory already exists; do you want to rename the run? (y/n): " newdir

	if [ $newdir == "y" ]; then
		read -p ">> Enter new model id (e.g. TOM12_PT_KF01): " id

		modelDir=$basedir$id
		simulation=$(echo $id | awk -F'_' '{print $3}')
	fi

	echo ""
fi

if [ ! -d $modelDir ]; then
	mkdir $modelDir
fi

# Copy the setUpData file to the directory
cp $setUpDatafile $modelDir
cd $modelDir

# ----- Create links -----
rm -f opa

while IFS= read -r line; do
	if [ ! ${line:0:1} == "#" ]; then
		
		# Pre-link processing
		name=$(echo $line | awk -F':' '{print $1}')
		val=$(echo $line | awk -F':' '{print $2}')

		# Make links for all .nc files 
		if [[ $name == *"."* && $name != "namelist"* && $name != *".xml" ]]; then 

			if [[ $name == "restart"* ]]; then 
				# Only create link if restart file does not exist already (i.e. run already started in folder)
				if [ ! -f restart_0000.nc ]; then
					ln -fs $val $name
				fi
			else
				ln -fs $val $name
			fi
        	fi

		# Copy namelists in a way so changes can be made
		if [[ $name == "namelist"* ]]; then
			if [ -f $name ]; then
				echo $name " exists so no fresh copy made "
			else
				cp $val $name
			fi
		fi

		# Copy xml files in a way so changes can be made
		if [[ $name == *".xml" ]]; then
			if [ -f $name ]; then
				echo $name " exists so no fresh copy made "
			else
				cp $val $name
			fi
		fi

		# Copy the executable over, good to keep these.
		if [[ $name == "opa"*$Model ]]; then
			echo "copying " $val $name " for " $Model

			cp $val $name
			ln -s $name opa
		fi
	fi
done < $dataFileFullPath

# ----- Copy in compiler key -----
cp $compKey .

grep key_trc_piic $compKey > tmp
if [ -s tmp ]; then
	PIIC=piic
	echo ${PIIC^^}
fi
rm tmp

# ----- Process flags -----
# CO2
rm -f atmco2.dat

echo $CO2
if [ $CO2 == "VARIABLE" ]; then
	ln -s atmco2.dat.variable atmco2.dat
else
	ln -s atmco2.dat.static atmco2.dat
fi

# Forcing and type
echo $forcing

echo $type
if [ $type == "BIAS" ]; then
	rm -f namelist_ref_era_first_year
	ln -fs namelist_ref_era_looping_first_year namelist_ref_era_first_year

	rm -f namelist_ref_era
	ln -fs namelist_ref_era_looping namelist_ref_era
fi

# Initial year; if a CPU based restart file does not exist, then this is the first year
if [ ! -f restart_0000.nc ]; then
	ln -s namelist_ref_era_first_year namelist_ref

	if [ $Model == "OFF" ]; then
		ln -s namelist_top_ref_era_first_year namelist_top_ref
	fi
else
	ln -s namelist_ref_era namelist_ref
	
	if [ $Model == "OFF" ]; then
		ln -s namelist_top_ref_era namelist_top_ref
	fi
fi

# Temperature and salinity restoring
TR=$( grep "nn_sstr "  namelist_ref | awk -F' ' '{print $3}' )
SR=$( grep "nn_sssr "  namelist_ref | awk -F' ' '{print $3}' )
LP=$( grep "traqsr   " namelist_ref | awk -F' ' '{print $3}' )

if [ $TR = 1 ]; then
	echo "TEMPERATURE RESTORING"
else
	echo "NO TEMPERATURE RESTORING"
fi

if [ $SR = 1 ] || [ $SR = 2 ]; then
	echo "SALINITY RESTORING"
else
	echo "NO SALINITY RESTORING"
fi

if [ $LP = ".true." ]; then
	echo "LIGHT PENETRATION TRUE"
else
	echo "LIGHT PENETRATION FALSE"
fi

# Get code version
codeVersion=$( grep "opa_*$Model" $setUpDatafile | awk -F'/' '{print$(NF-5)}' )

# ----- Create copies of files used for run -----
# Get dgom file
if [ ! -f dgom ]; then
	cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/dgom dgom
fi

# Get tidyup scripts
cp -n /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/tidyupJob .
cp -n /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/tidyup.sh .

# Get breakdown scripts
cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/breakdown/breakdown*.py .

# If breakdown_parms does not exist (as specified in setUpData file) copy in default
if [ ! -f breakdown_parms ]; then
	echo "Copying in default script for breakdown_parms"
	cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/breakdown/breakdown_parms breakdown_parms
fi

# Get monitor scripts and files
if [ $Model == "OFF" ]; then
	cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/monitorOFF/* .
	# cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/monitorOFFLong/* .
else
	# cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/monitor/* .
	cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/monitorLong/* .
fi

# Save parameters needed for creating html file
echo $id $codeVersion $(date '+%d-%b-%Y') $yearStart $yearEnd ${CO2,,} $forcing ${type,,} $TR $SR > html_parms

# Get setUpRun script
cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/run/setUpRun.sh .

# Copy in PlankTOM code for reference
cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/src/TOP/PlankTOM/*.F90 .

cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/src/OCE/TRA/traqsr.F90 .
cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/src/OCE/stpmlf.F90 .
cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/src/OCE/stprk3_stg.F90 .
cp /gpfs/home/avd22gnu/scratch/nemo/KRF12/src/OCE/nemogcm.F90 .


# ----- Export parameters the dgom file will need -----
yearToRun=$yearStart

echo "Exporting " $yearToRun $yearEnd $basedir $modelDir $simulation $Model
export yearToRun yearStart yearEnd basedir modelDir simulation Model

# ----- Output runtime estimate -----
# Uses a standard runtime of ~25 mins for a one year run with rdt = 5400 on 48 cores

CORES=$( grep "#SBATCH --ntasks=" dgom | head -1 | awk -F'=' '{print $2}' )
ITEND=$( grep "nn_itend" namelist_ref | head -1 | awk -F' ' '{print $3}' )
mRTME=$( awk -v c="$CORES" -v i="$ITEND" -v e="$yearEnd" -v s="$yearStart" 'BEGIN { printf "%.2f", 25 * (48 / c) * (i / 5840) * (e - s + 1) }' </dev/null )
hRTME=$( awk -v m="$mRTME" 'BEGIN { printf "%.2f", m / 60 }' </dev/null )
dRTME=$( awk -v m="$mRTME" 'BEGIN { printf "%.2f", m / 1440 }' </dev/null )

echo ""
printf ">> Estimated runtime (mins) : %7.2f\n" $mRTME
printf ">> Estimated runtime (hrs)  : %7.2f\n" $hRTME
printf ">> Estimated runtime (days) : %7.2f\n" $dRTME
echo ""

read -p "Press any key to continue (CTRL+C otherwise)"

sbatch -J${simulation}${yearToRun} < dgom

echo "To check status of job 'squeue | grep <you user name>' "

# ----- Save model details -----
echo -e $2 "\t"$(date '+%d %b %T %Y') "\t"$codeVersion "\t\t"$yearStart "\t\t"$yearEnd "\t\t"${PIIC^^} "\t\t"$CO2 "\t"$forcing "\t\t"$type "\t"$TR "\t\t"$SR >> /gpfs/home/avd22gnu/scratch/ModelRuns/NEMO5/modelTable.txt

if [ $Model == "OFF" ]; then
	echo $2 "("$(date '+%a %d %b %T %Z %Y')")" >> /gpfs/home/avd22gnu/scratch/ModelRuns/NEMO5/modelRunsOFF.txt
	vi /gpfs/home/avd22gnu/scratch/ModelRuns/NEMO5/modelRunsOFF.txt
else
	echo $2 "("$(date '+%a %d %b %T %Z %Y')")" >> /gpfs/home/avd22gnu/scratch/ModelRuns/NEMO5/modelRuns.txt
	vi /gpfs/home/avd22gnu/scratch/ModelRuns/NEMO5/modelRuns.txt
fi
