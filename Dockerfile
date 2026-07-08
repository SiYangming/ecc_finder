FROM continuumio/miniconda3:latest

LABEL maintainer="ecc_finder"
LABEL description="ecc_finder: A robust and accurate detection tool to detect eccDNA using Illumina and ONT sequencing"
LABEL version="1.0.0"

SHELL ["/bin/bash", "-c"]

WORKDIR /app

COPY environment.yml /app/environment.yml

RUN conda env create -f /app/environment.yml && \
    conda clean -afy && \
    echo "conda activate ecc_finder" >> ~/.bashrc

ENV PATH=/opt/conda/envs/ecc_finder/bin:/opt/conda/bin:$PATH
ENV LC_ALL=C.UTF-8
ENV LANG=C.UTF-8

COPY . /app

RUN /opt/conda/envs/ecc_finder/bin/pip install --no-deps .

WORKDIR /data

CMD ["ecc_finder.py", "--help"]
