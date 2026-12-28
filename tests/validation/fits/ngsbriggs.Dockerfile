# ngsBriggs has no release image and no Bioconda package. It states no licence, so
# it is built here to be run, and nothing of it is kept in this repository.
FROM debian:trixie-slim
RUN apt-get update -qq && apt-get install -y -qq --no-install-recommends ca-certificates curl make g++ libhts-dev zlib1g-dev >/dev/null
ARG COMMIT=a1239fff80c38ab59f286e35359c8f2afab4a830
RUN curl -sL https://github.com/RAHenriksen/ngsBriggs/archive/$COMMIT.tar.gz | tar xz && mv ngsBriggs-$COMMIT /src && cd /src && make HTSSRC=systemwide >/dev/null && cp ngsbriggs /usr/local/bin/
