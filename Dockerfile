FROM docker.1ms.run/library/python:3.9-slim

# Install bedtools + build deps + procps (nextflow task metrics) → compile → cleanup
RUN apt-get update && apt-get install -y --no-install-recommends \
    bedtools procps build-essential libfreetype6-dev pkg-config \
    && pip install --no-cache-dir -i https://pypi.tuna.tsinghua.edu.cn/simple \
        numpy pandas matplotlib pybedtools \
    && pip cache purge \
    && apt-get remove -y build-essential libfreetype6-dev pkg-config \
    && apt-get autoremove -y && apt-get clean \
    && rm -rf /var/lib/apt/lists/* /root/.cache

# Copy standalone scripts
COPY bin/ /opt/ecc_finder_slim/bin/
RUN chmod +x /opt/ecc_finder_slim/bin/*.py
ENV PATH="/opt/ecc_finder_slim/bin:${PATH}"

WORKDIR /data
CMD ["python", "-c", "import numpy, pandas, pybedtools; print('ecc_finder_slim ready')"]
