#!/usr/bin/env bash

########################
###### Description
########################
# Helps to donwload all necessary data.

# Handle errors
set -e          # exit on any non-0 exit status
set -o pipefail # exit on any non-0 exit status in pipe

# Download data for /data/additional/ directory
echo "~~~~~~~~~ Downloading files for /data/additional/ directory"
cd ./data/additional/
chmod +x .download_data.sh
./.download_data.sh
echo "+++++ DONE +++++"
cd -

# Download data for /data/masterTable/ directory
echo "~~~~~~~~~ Downloading files for /data/masterTable/ directory"
cd ./data/masterTable/
chmod +x .download_data.sh
./.download_data.sh
echo "+++++ DONE +++++"
cd -

# Notify when completed
echo "######## COMPLETED ########"
