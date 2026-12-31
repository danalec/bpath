# Containerized Artifact Evaluation environment for bpath.
# Build:  docker build -t bpath-ae .
# Verify: docker run --rm bpath-ae
# Fetch:  docker run --rm -v "$PWD/build/datasets:/workspace/build/datasets" bpath-ae ./reproduce.sh --fetch-data

FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    ca-certificates \
    clang \
    clang-format \
    clang-tidy \
    lld \
    llvm \
    cmake \
    curl \
    git \
    libboost-dev \
    ninja-build \
    nodejs \
    python3 \
    xz-utils \
    zstd \
    && rm -rf /var/lib/apt/lists/*

# Install Lean 4 (elan) so reproduce.sh --verify executes Lean axiom checks.
ENV ELAN_HOME=/opt/elan
ENV PATH="/opt/elan/bin:${PATH}"
RUN curl -fsSL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh -o /tmp/elan-init.sh \
    && sh /tmp/elan-init.sh -y --no-modify-path \
    && rm -f /tmp/elan-init.sh

WORKDIR /workspace
COPY . /workspace

RUN chmod +x /workspace/reproduce.sh /workspace/tools/fetch_datasets.py \
    && if [ -f /workspace/lean/lean-toolchain ]; then \
         cd /workspace/lean && elan toolchain install "$(cat lean-toolchain)" \
         && lake exe cache get; \
       fi

CMD ["./reproduce.sh", "--verify"]
