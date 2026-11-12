The files we got are in tar format. First we have to unzip them

```sh
# change directory to where the tar files are first
# unzip the tar files into the name of its folder
for file in *.tar; do
    dir_name="${file%.tar}"
    mkdir -p "$dir_name"
    echo "Unzipping $file into $dir_name"
    tar -xf "$file" -C "$dir_name"
done
```

For downloading the data from AWS:
```sh
project_dir=/mnt/v/RAGE24_LongRead/bulk_long_read
raw_dir=$project_dir/raw/2025_05
cd $raw_dir

# view contents
mamba activate general
aws s3 sync s3://admbps43/ $raw_dir --endpoint-url=https://s3.us-east-1.wasabisys.com
```