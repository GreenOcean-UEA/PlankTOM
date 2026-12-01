# Coupling NEMO5 with PlankTOM

PlankTOM couples to NEMO5 using the [`MY_TRC` interface](https://sites.nemo-ocean.io/user-guide/tracers.html#my-trc-interface-for-coupling-external-bgc-models).

You will first need to add the following lines to your nemo config fcm file (usually called `cpp_CONFIG_NAME.fcp`):
```
src::PlankTOM::src	<PlankTOM_DIR>/src

bld::pp::PlankTOM 1
bld::tool::fppflags::PlankTOM	%FPPFLAGS
```

Where `<PlankTOM_DIR>` is the *full path* to the directory containing the PlankTOM code.

To build the config, we have to use makenemo in the following way:
```bash
makenemo -n 'CONFIG' -m '<arch_my_machine>' -j 8 -e '<PlankTOM_DIR>/ext/nemo-5'
```
