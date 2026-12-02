#!/bin/bash

# Update: I added --rerun-triggers mtime.
# This means only modification time is used to trigger pipeline reruns.
# In particular, code changes will not trigger re-runs!
args="$@"
snakemake \
--configfile config/config-main.yaml \
--rerun-triggers mtime \
-s master.snakefile \
${args}

