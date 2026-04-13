FROM ubuntu:22.04
SHELL ["/bin/bash", "-c"]


LABEL org.opencontainers.image.authors="Teemu Rintala <teemu.rintala@uef.fi>, Matthias Hübenthal <mhuebenthal@dermatology.uni-kiel.de>"

ENV DEBIAN_FRONTEND=noninteractive 
ENV TZ=Europe/Berlin

RUN apt update --fix-missing
RUN apt install -y \
	sudo \
	curl \
	gdebi-core \
	build-essential \
	cmake \
	git \
	libsqlite3-0 \
	libxkbcommon-x11-0 \
	libnss3 \
	libatk1.0-0 \
	libatk-bridge2.0-0 \
	libcups2 \
	libgtk-3-0 \
	libgbm1 \
	libasound2 \
	zlib1g-dev \
	libncurses5-dev \
	libgdbm-dev \
	libnss3-dev \
	libssl-dev \
	libclang-dev \
	psmisc \
	libreadline-dev \
	libffi-dev \
	libsqlite3-dev \
	libbz2-dev \
	r-base \
	r-base-dev \
	r-recommended \
	r-cran-ggplot2 \
	r-cran-devtools \
	r-cran-igraph \
	r-cran-biocmanager \
	r-bioc-biobase \
	r-bioc-biocparallel \
	r-bioc-hdf5array \
	r-bioc-rhdf5 \
	r-cran-cowplot \
	r-cran-reticulate \
	r-cran-magrittr \
	r-cran-forcats \
	r-cran-corrplot \
	r-bioc-delayedarray \
	r-cran-rtsne \
	r-cran-uwot \
	r-bioc-basilisk.utils \
	r-bioc-dir.expiry \
	r-cran-stringi \
	r-cran-corpcor \
	r-cran-rcolorbrewer \
	r-cran-dplyr \
	r-cran-tidyr \
	r-cran-reshape2 \
	r-cran-matrixstats \
	r-cran-gridextra \
	r-cran-ggrepel \
	r-cran-rcppeigen \
	r-cran-rspectra \
	r-cran-factominer \
	r-cran-r.utils \
	r-bioc-annotationdbi \
	r-bioc-biomart \
	r-bioc-graph \
	r-bioc-gsva \
	r-bioc-org.hs.eg.db \
	r-bioc-stringdb \
	r-bioc-complexheatmap \
	r-cran-ape \
	r-cran-pheatmap \
	r-cran-gridbase \
	r-cran-rngtools \
	r-cran-nmf \
	r-cran-registry \
	r-cran-rcppgsl \
	r-cran-rcppparallel \
	r-cran-gmp \
	r-cran-estimability \
	r-cran-jquerylib \
	r-cran-dichromat \
	r-cran-multcompview \
	r-cran-emmeans \
	r-cran-ecosolver \
	r-cran-rmpfr \
	r-cran-rlang \
	r-cran-tzdb \
	r-cran-cpp11 \
	r-cran-vctrs \
	r-cran-tibble \
	r-cran-pillar \
	r-cran-cli \
	r-cran-glue \
	r-cran-lifecycle \
	r-cran-htmltools \
	r-bioc-edger \
	r-bioc-limma \
	r-cran-readxl \
	locales

RUN locale-gen en_US.UTF-8

RUN R --quiet -e "remotes::install_version('Matrix', version = '1.6-1')"
RUN R --quiet -e "BiocManager::install('ggh4x', update = FALSE)"
RUN R --quiet -e "BiocManager::install('Rgraphviz', update = FALSE)"
RUN R --quiet -e "BiocManager::install('supraHex', update = FALSE)"
RUN R --quiet -e "devtools::install_github('cran/dnet', upgrade = 'never')"
RUN R --quiet -e "BiocManager::install('fgsea', update = FALSE)"
RUN R --quiet -e "BiocManager::install('iClusterPlus', update = FALSE)"
RUN R --quiet -e "BiocManager::install('MOFA2', update = FALSE)"
RUN R --quiet -e "BiocManager::install('KEGGgraph', update = FALSE)"
RUN R --quiet -e "BiocManager::install('ROntoTools', update = FALSE)"
RUN R --quiet -e "devtools::install_git('https://git.bioconductor.org/packages/ANF', upgrade = 'never')"
RUN R --quiet -e "devtools::install_github('theislab/kBet', upgrade = 'never')"
RUN R --quiet -e "install.packages('InterSIM', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "devtools::install_github('trintala/IntNMF', upgrade = 'never')"
RUN R --quiet -e "install.packages('fontawesome', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('bslib', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('diagram', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('timechange', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('hardhat', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('clock', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('ClusterR', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('babelgene', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('osqp', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('scs', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('pals', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "install.packages('msigdbr', repos = 'http://cran.rstudio.com/')"
RUN R --quiet -e "devtools::install_github('cvxgrp/CVXR', ref = 'clarabel_interface', upgrade = 'never')"
RUN R --quiet -e "devtools::install_github('UEFBiomedicalInformaticsLab/COPS', ref = 'dev', upgrade = 'never', dependencies = FALSE)"
RUN R --quiet -e "install.packages('ggExtra', repos = 'http://cran.rstudio.com/')"

# RStudio for GUI
RUN curl -O https://download1.rstudio.org/electron/jammy/amd64/rstudio-2023.12.1-402-amd64.deb
RUN gdebi -n rstudio-2023.12.1-402-amd64.deb
