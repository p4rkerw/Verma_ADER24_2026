# docker build --tag=<dockerhub-user>/isoseq:1.0.8 -f IsoSeq_v1_0_8.dockerfile .
# docker push <dockerhub-user>/isoseq:1.0.8
# singularity pull -F docker://<dockerhub-user>/isoseq:1.0.8
# To test: singularity shell isoseq_1.0.8.sif
FROM mambaorg/micromamba:2.8

# create the environment with all needed packages in one step and clean up
RUN micromamba create -n isoseq_all
RUN micromamba install -n isoseq_all -c conda-forge \
    libgcc libstdcxx-ng
RUN micromamba install -n isoseq_all -c bioconda \
      isoseq lima pbtk pbmm2 pbskera pbpigeon=1.4.0 \
      # cleans the cache
    && micromamba clean --all --yes
RUN micromamba install -n isoseq_all -c conda-forge -c bioconda python=3.12 isoquant=3.13.1

# make isoseq_all the default active env at container runtime
ENV ENV_NAME=isoseq_all
