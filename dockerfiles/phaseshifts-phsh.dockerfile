# This image has phaseshifts, its library and a Fortran compiler:
#
#   docker run -v /path/to/input/data:/data IMAGE [<phsh-args> ...]
#
# The programs of Barbieri and Van Hove are not in it, and an image with them must not be published. For --backend bvh
# each user fetches them once into the volume /programs:
#
#   docker run -it -v phaseshifts-programs:/programs --entrypoint phaseshifts IMAGE fetch-bvh
#   docker run -v phaseshifts-programs:/programs -v /path/to/input/data:/data IMAGE --backend bvh [<phsh-args> ...]
ARG PYTHON_VERSION=3.12
FROM python:${PYTHON_VERSION}-slim AS builder

WORKDIR /build
COPY . /build/
RUN pip wheel --no-cache-dir --no-deps --wheel-dir /build/wheels .

FROM python:${PYTHON_VERSION}-slim AS runtime

RUN apt-get update \
  && apt-get install --yes --no-install-recommends gfortran \
  && apt-get clean --yes \
  && rm -rf /var/lib/apt/lists/*

# Extras for phaseshifts must be provided in list syntax, e.g. "[atorb,input]"
ARG PHASESHIFTS_EXTRAS=""
COPY --from=builder /build/wheels /wheels
RUN pip install --no-cache-dir "$(echo /wheels/phaseshifts*.whl)${PHASESHIFTS_EXTRAS}"

ENV PHASESHIFTS_BVH_DIR=/programs
VOLUME /programs
WORKDIR /data

HEALTHCHECK NONE

ENTRYPOINT [ "phsh.py" ]
