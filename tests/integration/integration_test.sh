#!/bin/bash
# Script for setting up run for the integration test
#
# PlankTOM (this repository) is built inside a NEMO checkout, normally
# NEMO5-PlankTOM with this repository as its PlankTOM-NEMO-V5 submodule.
# --nemo_dir gives the NEMO checkout; it defaults to the repository this one is
# a submodule of.

# Fixed Variables
DAT_FILE=setUpData_integration.dat
RUN_NAME=integration
CONFIG_NAME=ORCA2_ICE_PlankTOM_test
ALL_KEYS_LIST="key_si3 key_top key_xios key_qco key_vco_1d3d key_RK3 key_nosignedzero key_trc_dms key_trc_n2o key_trc_cfc11 key_trc_piic key_trc_foram key_trc_ch4 key_trc_atmco2"

# Arguments
ARCH=""
NCPUS=1
SCRATCH=""
XIOS_PATH=""
DATA_PATH=""
CONTAINER=""
GOLDEN_DIR=""
RUN="yes"
CLEANUP="yes"
ALL_KEYS=""
SHORT_TIMESTEPS=16
LONG_TIMESTEPS=5840
TIMESTEPS=$SHORT_TIMESTEPS
EOPHIS=""
ENM_DIR=""
INSTANT_OUTPUT=""
NEMO_DIR=""

# Scratch is assumed to be accessible from the home directory

if [[ "$1" =~ ^-- ]]; then
    # Named arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            --no-run)
                echo "Skipping a run and just checking output files"
                RUN=""
                shift 1
                ;;
            --no-cleanup)
                echo "Keeping previous model run directory"
                CLEANUP=""
                shift 1
                ;;
            --long-run)
                echo "Long integration test selected"
                TIMESTEPS=$LONG_TIMESTEPS
                shift 1
                ;;
            --all-keys)
                echo "Building with all optional cpp keys enabled"
                ALL_KEYS="yes"
                shift 1
                ;;
            --arch)
                ARCH="$2"
                shift 2
                ;;
            --ncpus)
                NCPUS="$2"
                shift 2
                ;;
            --scratch)
                SCRATCH="$2"
                shift 2
                ;;
            --xios_path)
                XIOS_PATH="$2"
                shift 2
                ;;
            --data_path)
                DATA_PATH="$2"
                shift 2
                ;;
            --container_file)
                CONTAINER_FILE="$2"
		        CONTAINER="apptainer exec $CONTAINER_FILE"
                shift 2
                ;;
            --golden_data_dir)
                GOLDEN_DIR="$2"
                shift 2
                ;;
            --eophis)
                echo "Eophis coupled mode enabled"
                EOPHIS="yes"
                shift 1
                ;;
            --enm_dir)
                ENM_DIR="$2"
                shift 2
                ;;
            --nemo_dir)
                NEMO_DIR="$2"
                shift 2
                ;;
            --instant-output)
                echo "Short run will write per-time-step output (file_def_nemo_instant.xml)"
                INSTANT_OUTPUT="yes"
                shift 1
                ;;
            *)
                echo "ERROR: unknown argument '$1' (arguments are space-separated, e.g. --arch gcc-hali)"
                exit 1
                ;;
        esac
    done
fi


# Check all necessary variables are set

declare -A IMPORTANT_VARS
IMPORTANT_VARS=( ["ARCH"]=$ARCH ["SCRATCH"]=$SCRATCH ["XIOS_PATH"]=$XIOS_PATH ["DATA_PATH"]=$DATA_PATH )

for key in "${!IMPORTANT_VARS[@]}"
do
	value=${IMPORTANT_VARS[$key]}
	if [[ "$value" == "" ]]; then
		echo "'$key' value not set! Cannot run without this"
		exit 1
	fi
done
modelDir="${SCRATCH}/$RUN_NAME"

# PlankTOM: this repository (two levels above this script)
PLANKTOM_DIR=$(cd "$(dirname "$0")/../.." && pwd)
export PLANKTOM_DIR   # read by the test config's cpp file (src::PlankTOM::src %PLANKTOM_DIR/src)

# NEMO: given with --nemo_dir, or the repository this one is a submodule of
if [[ -z "$NEMO_DIR" ]]; then
    NEMO_DIR=$(git -C "$PLANKTOM_DIR" rev-parse --show-superproject-working-tree 2>/dev/null)
fi
if [[ -z "$NEMO_DIR" || ! -x "$NEMO_DIR/makenemo" ]]; then
    echo "ERROR: no NEMO checkout found (looked for makenemo in '${NEMO_DIR}')."
    echo "       Run from the PlankTOM-NEMO-V5 submodule of NEMO5-PlankTOM, or pass --nemo_dir /path/to/NEMO5-PlankTOM"
    exit 1
fi
NEMO_DIR=$(cd "$NEMO_DIR" && pwd)
echo "PlankTOM: $PLANKTOM_DIR"
echo "NEMO:     $NEMO_DIR"

# Builds and run setup happen in the NEMO checkout
cd "$NEMO_DIR"

# Default iodef, monthly outputs
IODEF="file_def_nemo.xml"
if [ $TIMESTEPS == $SHORT_TIMESTEPS ]; then
    if [ -n "$INSTANT_OUTPUT" ]; then
        # Per-time-step output of the fields used by the ENM demo
        IODEF="file_def_nemo_instant.xml"
    else
        # If doing a short run, want output daily
        IODEF="file_def_nemo_daily.xml"
    fi
elif [ -n "$INSTANT_OUTPUT" ]; then
    echo "WARNING: --instant-output only applies to the short run; using monthly output"
fi
if [ -n "$RUN" ] && [ ! -f "$NEMO_DIR/cfgs/$CONFIG_NAME/EXP00/$IODEF" ]; then
    echo "ERROR: $NEMO_DIR/cfgs/$CONFIG_NAME/EXP00/$IODEF not found"
    exit 1
fi

if [ -n "$RUN" ]; then

    # Delete previous modelRun directory if cleanup is enabled and clean build
    if [ -d $modelDir ]; then
        if [ -n "$CLEANUP" ]; then
            echo "Deleting previous model run directory at $modelDir"
            rm -rf $modelDir
            echo "Cleaning the build"
            $CONTAINER ./makenemo -n $CONFIG_NAME --clean -y
        else
            echo "Keeping previous model run directory at $modelDir and the build"
            echo "WARNING: This may cause issues with integration test checks."
        fi
    fi

    # Run build
    echo "Building with the config: $CONFIG_NAME"
    CPP_FILE=cfgs/$CONFIG_NAME/cpp_${CONFIG_NAME}.fcm
    BUILD_EXTRA_ARGS=()
    CPP_FILE_BACKUP=""
    # key_oasis3 (OASIS coupling, needed for --eophis) is not in the cpp file;
    # it is added here only for coupled runs, so uncoupled builds need no OASIS.
    OASIS_KEY=""
    if [ -n "$EOPHIS" ]; then
        OASIS_KEY="key_oasis3"
    fi
    if [ -n "$ALL_KEYS" ]; then
        BUILD_EXTRA_ARGS=(--def_key "$ALL_KEYS_LIST $OASIS_KEY")
    elif [ -n "$OASIS_KEY" ]; then
        BUILD_EXTRA_ARGS=(--add_key "$OASIS_KEY")
    fi
    if [ ${#BUILD_EXTRA_ARGS[@]} -gt 0 ]; then
        # makenemo's --def_key/--add_key rewrite cpp_<config>.fcm in place, so back it up first
        CPP_FILE_BACKUP=$(mktemp)
        cp "$CPP_FILE" "$CPP_FILE_BACKUP"
    fi
    $CONTAINER ./makenemo -n $CONFIG_NAME -m $ARCH -j 4 -e "$PLANKTOM_DIR/ext/nemo-5" "${BUILD_EXTRA_ARGS[@]}"
    build_status=$?

    echo "Keys are: "
    cat $CPP_FILE
    echo ""
    if [ -n "$CPP_FILE_BACKUP" ]; then
        # Restore the tracked cpp file so the working tree isn't left dirty for future runs
        cp "$CPP_FILE_BACKUP" "$CPP_FILE"
        rm -f "$CPP_FILE_BACKUP"
    fi
    # Run setup

    if [ $build_status -ne 0 ]; then
        echo "ERROR: Build failed!"
        exit 1
    fi

    echo "Build completed!"
    cd run
    echo "Creating setup data for integration test"
    echo "integration ${SCRATCH} ${NEMO_DIR}/run ${DATA_PATH} ${NEMO_DIR} $XIOS_PATH ${CONFIG_NAME}"

    $CONTAINER ./create_setup_data.sh integration ${SCRATCH} ${NEMO_DIR}/run ${DATA_PATH} ${NEMO_DIR} $XIOS_PATH ${CONFIG_NAME} $IODEF

    if [ $? -ne 0 ]; then
        echo "ERROR: Failed to create a setUpData file!"
	exit 1
    fi

    echo "Copy across the 1940 data"
    if [ ! -d $modelDir ]; then
      mkdir $modelDir
    fi
    cp $DATA_PATH/Forcing_1940/* $modelDir/

    cd $modelDir
    # Set up the run directory
    $NEMO_DIR/run/setUpTest.sh $NEMO_DIR/run $DAT_FILE $RUN_NAME

    if [ -n "$EOPHIS" ]; then
        if [ ! -f $PLANKTOM_DIR/inference/enm_hub.py ]; then
            echo "ERROR: Could not find $PLANKTOM_DIR/inference/enm_hub.py for eophis coupled mode"
            exit 1
        fi
        cp $PLANKTOM_DIR/inference/*.py ./
        if [ $? -ne 0 ]; then
            echo "ERROR: Failed to copy inference Python files to run directory"
            exit 1
        fi
    fi

    TIMESTEP_FILES=("namelist_ref" "namelist_ref_all_years" "namelist_ref_era" "namelist_ref_era_first_year" "namelist_ref_era_looping" "namelist_ref_first_year" "namelist_ref_loop")

    # Set number of timesteps
    for file in "${TIMESTEP_FILES[@]}"
    do
        sed -i "/nn_itend/c\nn_itend = $TIMESTEPS" $modelDir/$file
    done

    if [ -n "$EOPHIS" ]; then
        # clean working directory
        touch namcouple
        rm namcouple*

        # execute eophis in preproduction mode to generate namcouple
        mpirun -np 1 $CONTAINER python3 ./predict_cod.py --mode coupling --exec preprod --model-dir $ENM_DIR --config-dir $modelDir
        if [ $? -ne 0 ]; then
            echo "ERROR: eophis preproduction failed"
            exit 1
        fi

        # save eophis preproduction logs
        if [ -f eophis.out ]; then mv eophis.out eophis_preprod.out; fi
        if [ -f eophis.err ]; then mv eophis.err eophis_preprod.err; fi

        # run coupled NEMO-Python
        mpirun -np $(($NCPUS-1)) $CONTAINER ./opa : -np 1 $CONTAINER python3 ./predict_cod.py --mode coupling --exec prod --model-dir $ENM_DIR --config-dir $modelDir
    else
        mpirun -n $NCPUS $CONTAINER ./opa
    fi

fi

# If the golden data dir is not supplied, use the default
if [[ $GOLDEN_DIR == "" ]]; then
	GOLDEN_DIR=$PLANKTOM_DIR/tests/golden
fi
RESULT_DIR=$SCRATCH/$RUN_NAME

test_passed=0
# Diff the scratch file ocean.output and the test fixtures version
# if it exists

echo ""
if [ ! -f $RESULT_DIR/ocean.output ]; then
    echo "Integration test failed: No ocean.output file produced to compare against"
elif [ ! -f $GOLDEN_DIR/ocean.output ]; then
    echo "Integration test failed: no golden ocean.output at $GOLDEN_DIR"
else
    echo "Comparing ocean.output against golden reference."
    diff $GOLDEN_DIR/ocean.output $RESULT_DIR/ocean.output
    if [ $? -eq 0 ]; then
        echo "  - ocean.output matches golden reference."
        test_passed=1
    else
        echo "Integration test failed: ocean.output differs from golden reference."
    fi
fi

cd $PLANKTOM_DIR/tests/integration

echo "Comparing *_ptrc_T.nc against golden reference at ${GOLDEN_DIR}"
ptrc_files=$(find "$RESULT_DIR" -maxdepth 1 -type f -name '*_ptrc_T.nc' -print | sort)

if [ -z "$ptrc_files" ]; then
    echo "Integration test failed: no *_ptrc_T.nc files produced in $RESULT_DIR"
    test_passed=0
else
    for file in $ptrc_files; do
        if [ ! -f "$GOLDEN_DIR/$(basename "$file")" ]; then
            echo -e "  - ${file} \tMISSING golden file $GOLDEN_DIR/$(basename "$file")"
            test_passed=0
            continue
        fi
        python3 test_output.py $(basename "$file") $GOLDEN_DIR $RESULT_DIR -r 1e-14
        file_status=$?
        echo -en "  - ${file} \t"
        if [ $file_status -eq 0 ]; then
            echo "matches"
        else
            echo "NOT matching"
            test_passed=0
        fi
    done
fi

if [ $test_passed -eq 1 ]; then
    echo "Integration test passed!"
    exit 0
else
    echo "Integration test failed."
    exit 1
fi
