#!/bin/bash
#PBS -l select=1:ncpus=2:mem=80gb
#PBS -l walltime=72:00:00
#PBS -A "CUBISB"
#PBS -N "nxf_ATGL_0.4"
#---------------------------

#limit memory allocation of nextflow run
export NXF_OPTS="-Xms500M -Xmx10G"
export NXF_OFFLINE="true"
export NXF_SINGULARITY_CACHEDIR="/gpfs/project/projects/medbioinf/projects/cubi/resources/nxf_cache/"
export NXF_DISABLE_CHECK_LATEST="true"

#load necessary conda module
module load Miniconda/3
#module load Singularity

# define variables
workdir="/gpfs/project/projects/medbioinf/projects/cubi/projects/project-run-visium-P1"
rundir=${workdir}"/runs_nxf/run_ATGL"

#go into execution folder and activate conda environment.
conda activate ${workdir}"/../rnaseq_seq3105/exe_env/"
cd ${rundir}

#run nf-core/rnaseq
nextflow run \
    ${workdir}"/nf-core-spatialtranscriptomics_dev/dev/" \
    -profile singularity,hilbert \
    -c ${workdir}"/project-dev-fischer-spatial/scripts/nfx_st/run.config" \
    -params-file ${workdir}"/project-dev-fischer-spatial/scripts/nfx_st/nxf_st_ATGL-params.json" \
    -resume -offline
