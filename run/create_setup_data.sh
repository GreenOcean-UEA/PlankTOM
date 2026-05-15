#!/bin/bash

# Script to generate PlankTOM-NEMO setup data files from template
# Usage: create_setup_data.sh [OPTIONS]
#
# Arguments can be positional or named:
# Positional: create_setup_data.sh <name> <basedir> <breakdown_parms> <model_data> <model_code>
# Named: create_setup_data.sh --name <name> --basedir <basedir> --breakdown_parms <breakdown_parms> --model_data <model_data> --model_code <model_code>

set -e  # Exit on any error

# Function to display usage
usage() {
    echo "Usage: $0 [OPTIONS]"
    echo ""
    echo "Generate PlankTOM-NEMO setup data file from template"
    echo ""
    echo "Positional arguments:"
    echo "  $0 <name> <basedir> <breakdown_parms> <model_data> <model_code> <xios_path> [config_name]"
    echo ""
    echo "Named arguments:"
    echo "  --name <name>                    Name for the output file (setUpData_<name>.dat)"
    echo "  --basedir <basedir>              Base directory path for saving model run data"
    echo "  --breakdown_parms <path>         Path to breakdown parameters file"
    echo "  --model_data <path>              Path to model data directory"
    echo "  --model_code <path>              Path to model code directory"
    echo "  --xios_path <path>               Path to xios_server.exe"
    echo "  --config_name <name>             Configuration name (default: ORCA2_LIM_PlankTOM)"
    echo "  --iodef_file <name>              Name of iodef xml file (default: iodef_tom12piicc14.xml)"
    echo ""
    echo "Options:"
    echo "  -h, --help                       Show this help message"
    echo ""
    echo "Examples:"
    echo "  $0 test /home/user/runs /home/user/breakdown.txt /data/model /code/model"
    echo "  $0 --name test --basedir /home/user/runs --breakdown_parms /home/user/breakdown.txt --model_data /data/model --model_code /code/model"
    echo "  $0 --name test --basedir /home/user/runs --breakdown_parms /home/user/breakdown.txt --model_data /data/model --model_code /code/model --config_name ORCA2_LIM_PlankTOM"
}

# Initialize variables
NAME=""
BASEDIR=""
BREAKDOWN_PARMS=""
MODEL_DATA=""
MODEL_CODE=""
XIOS_PATH=""
CONFIG_NAME="ORCA2_LIM_PlankTOM"  # Default value
IODEF="field_def_nemo-planktom.xml"

# Check if template file exists
TEMPLATE_FILE="setUpData_TEMPLATE.dat"
if [[ ! -f "$TEMPLATE_FILE" ]]; then
    echo "ERROR: Template file '$TEMPLATE_FILE' not found in current directory"
    exit 1
fi

# Parse arguments
if [[ $# -eq 0 ]]; then
    usage
    exit 1
fi

# Check if first argument is a help flag
if [[ "$1" == "-h" || "$1" == "--help" ]]; then
    usage
    exit 0
fi

# Determine if using positional or named arguments
if [[ "$1" =~ ^-- ]]; then
    # Named arguments
    while [[ $# -gt 0 ]]; do
        case $1 in
            --name)
                NAME="$2"
                shift 2
                ;;
            --basedir)
                BASEDIR="$2"
                shift 2
                ;;
            --breakdown_parms)
                BREAKDOWN_PARMS="$2"
                shift 2
                ;;
            --model_data)
                MODEL_DATA="$2"
                shift 2
                ;;
            --model_code)
                MODEL_CODE="$2"
                shift 2
                ;;
            --xios_path)
                XIOS_PATH="$2"
                shift 2
                ;;
            --config_name)
                CONFIG_NAME="$2"
                shift 2
                ;;
            --iodef_file)
		IODEF="$2"
		shift 2
		;;
            -h|--help)
                usage
                exit 0
                ;;
            *)
                echo "ERROR: Unknown option $1"
                usage
                exit 1
                ;;
        esac
    done
else
    # Positional arguments
    if [[ $# -lt 6 || $# -gt 8 ]]; then
        echo "ERROR: Expected 6 or 8 positional arguments, got $#"
        usage
        exit 1
    fi
    
    NAME="$1"
    BASEDIR="$2"
    BREAKDOWN_PARMS="$3"
    MODEL_DATA="$4"
    MODEL_CODE="$5"
    XIOS_PATH="$6"
    if [[ $# -gt 6 ]]; then
        CONFIG_NAME="$7"
    fi
    if [[ $# -gt 7 ]]; then
        IODEF="$8"
    fi
fi

# Validate that all required parameters are provided
if [[ -z "$NAME" || -z "$BASEDIR" || -z "$BREAKDOWN_PARMS" || -z "$MODEL_DATA" || -z "$MODEL_CODE" || -z "$XIOS_PATH" ]]; then
    echo "ERROR: All parameters are required"
    echo "Missing:"
    [[ -z "$NAME" ]] && echo "  - name"
    [[ -z "$BASEDIR" ]] && echo "  - basedir"
    [[ -z "$BREAKDOWN_PARMS" ]] && echo "  - breakdown_parms"
    [[ -z "$MODEL_DATA" ]] && echo "  - model_data"
    [[ -z "$MODEL_CODE" ]] && echo "  - model_code"
    [[ -z "$XIOS_PATH" ]] && echo "  - xios_path"
    usage
    exit 1
fi

echo "Validating paths..."

# Check if paths exist
ERRORS=0

if [[ ! -d "$BASEDIR" ]]; then
    echo "ERROR: Base directory does not exist: $BASEDIR"
    ERRORS=$((ERRORS + 1))
fi

if [[ ! -d "$BREAKDOWN_PARMS" ]]; then
    echo "ERROR: Breakdown parameters directory does not exist: $BREAKDOWN_PARMS"
    ERRORS=$((ERRORS + 1))
fi

if [[ ! -d "$MODEL_DATA" ]]; then
    echo "ERROR: Model data directory does not exist: $MODEL_DATA"
    ERRORS=$((ERRORS + 1))
fi

if [[ ! -d "$MODEL_CODE" ]]; then
    echo "ERROR: Model code directory does not exist: $MODEL_CODE"
    ERRORS=$((ERRORS + 1))
fi

if [[ ! -d "$XIOS_PATH" ]]; then
    echo "ERROR: XIOS directory does not exist: $XIOS_PATH"
    ERRORS=$((ERRORS + 1))
fi

if [[ $ERRORS -gt 0 ]]; then
    echo "Found $ERRORS error(s). Please fix the paths and try again."
    exit 1
fi

# Generate output filename
OUTPUT_FILE="setUpData_${NAME}.dat"

echo "Creating setup data file: $OUTPUT_FILE"
echo "Parameters:"
echo "  Name: $NAME"
echo "  Base directory: $BASEDIR"
echo "  Breakdown parameters: $BREAKDOWN_PARMS"
echo "  Model data: $MODEL_DATA"
echo "  Model code: $MODEL_CODE"
echo "  XIOS path: $XIOS_PATH"
echo "  Config name: $CONFIG_NAME"

# Create the output file by substituting variables
sed -e "s|\$BASEDIR|$BASEDIR|g" \
    -e "s|\$BREAKDOWN_PARMS|$BREAKDOWN_PARMS|g" \
    -e "s|\$MODEL_DATA|$MODEL_DATA|g" \
    -e "s|\$MODEL_CODE|$MODEL_CODE|g" \
    -e "s|\$XIOS_PATH|$XIOS_PATH|g" \
    -e "s|\$CONFIG_NAME|$CONFIG_NAME|g" \
    -e "s|\$IODEF|$IODEF|g" \
    "$TEMPLATE_FILE" > "$OUTPUT_FILE"

if [[ $? -eq 0 ]]; then
    echo "Successfully created: $OUTPUT_FILE"
else
    echo "ERROR: Failed to create output file"
    exit 1
fi

echo "Done."
