#!/bin/bash

base=$(pwd)

for binder in */; do
    binder=${binder%/}
    workdir="$base/$binder"
    cd "$workdir" || continue
    for j in {0..2}; do
        workdir="$base/$binder/$j"
        cd "$workdir" || continue
        cp "$base/job.sh" .
        pwd
        sbatch job.sh
    done
done

