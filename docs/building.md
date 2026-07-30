# Building NEMO5 with PlankTOM

PlankTOM couples to NEMO5 using the [`MY_TRC` interface](https://sites.nemo-ocean.io/user-guide/tracers.html#my-trc-interface-for-coupling-external-bgc-models).

To build PlankTOM, we have to use makenemo in the following way:
```bash
makenemo -n 'CONFIG' -m '<arch_my_machine>' -j 8 -e '<PlankTOM_DIR>'
```
Where `<PlankTOM_DIR>` is the *full path* to the directory containing the PlankTOM code.
