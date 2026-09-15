# Machine-specific Configuration of Integration Testing

## HALI

HALI cluster configuration for running PlankTOM integration tests.

### SLURM Job Script

Create `tests/integration/run_hali.sh`:

```bash
#!/bin/bash
#SBATCH --mail-type=ALL
#SBATCH --qos=ib
#SBATCH -p ib
#SBATCH -t 36:00:00
#SBATCH --job-name=plank
#SBATCH -o planktom.log
#SBATCH -e planktom.log
#SBATCH --mem 64G
#SBATCH --ntasks=48
#SBATCH --ntasks-per-node=48

module purge
module add python/anaconda/2023.07/3.11.4 gcc/9.2.0 netcdf/4.7.4/parallel/gcc-openmpi hdf5/1.10.6/gcc-openmpi mpi/openmpi/4.0.3/gcc/ib # nco/4.9.3/gcc-9.2.0
module list
set -x

SCRATCH=~/scratch/ModelRuns/
XIOS_PATH=/gpfs/software/ada/xios/2.0/gcc-openmpi/trunk/bin
DATA_PATH=~/scratch/PlankTOM-input-files-V5

# Defaults
GOLD_PATH=~/scratch/golden-short
LONG_RUN_FLAG=""

# Check for --long-run
for arg in "$@"; do
  if [[ "$arg" == "--long-run" ]]; then
    GOLD_PATH=~/scratch/golden-long
    LONG_RUN_FLAG="--long-run"
    break
  fi
done

echo "Starting integration_test..."
git branch --show-current

source venv/bin/activate
./integration_test.sh \
  --arch gcc-hali \
  --ncpus 48 \
  --scratch "$SCRATCH" \
  --xios_path "$XIOS_PATH" \
  --data_path "$DATA_PATH" \
  --golden_data_dir "$GOLD_PATH" \
  $LONG_RUN_FLAG
```

### Running

From the `tests/integration` folder:

```bash
cd tests
sbatch run_hali.sh
```

### Monitoring

```bash
squeue -u $USER
tail -f planktom.log
```