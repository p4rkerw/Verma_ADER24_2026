# CHASM
# set up Rstudio server and synology nas mount in this order:
```
1. restart computer
2. launch synology and map drive to S:
3. in wsl2 terminal map /mnt/s to S:
sudo mount -t drvfs S: /mnt/s
4. launch docker desktop
5. launch rstudio server docker container
6. confirm that the container can access mounted nas
```


