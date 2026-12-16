# Base image for running SRIM-2013 (a 32-bit Windows program) in batch mode: Debian with Wine and a virtual
# display. SRIM itself is not included: it is added by install_srim.sh (see the README).
#   docker build --platform linux/386 -t srim-wine:1 .
FROM debian:bookworm-slim
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends wine wine32 xvfb xauth unzip procps cabextract \
 && rm -rf /var/lib/apt/lists/*
RUN useradd -m srim
USER srim
ENV WINEPREFIX=/home/srim/.wine WINEARCH=win32 WINEDEBUG=-all DISPLAY=:99 HOME=/home/srim
WORKDIR /home/srim
