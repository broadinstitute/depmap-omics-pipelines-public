# Use a lightweight base image
FROM debian:stable-slim

# Install wget and ca-certificates to download the file
RUN apt-get update && apt-get install -y \
    wget \
    ca-certificates \
    libgomp1 \
    tabix \
    bcftools \
    && rm -rf /var/lib/apt/lists/*

# Set version as a variable for easy updates
ENV EAGLE_VERSION=2.4.1

# Download and extract the software directly into /opt
RUN wget http://data.broadinstitute.org/alkesgroup/Eagle/downloads/Eagle_v${EAGLE_VERSION}.tar.gz \
    && tar -xzvf Eagle_v${EAGLE_VERSION}.tar.gz -C /opt/ \
    && rm Eagle_v${EAGLE_VERSION}.tar.gz

# Add the eagle binary to the system PATH
# Note: The tarball extracts into a folder named Eagle_v2.4.1/
RUN ln -s /opt/Eagle_v${EAGLE_VERSION}/eagle /usr/local/bin/eagle

# Set working directory
WORKDIR /data

# Default command to verify installation
CMD ["eagle", "--help"]
