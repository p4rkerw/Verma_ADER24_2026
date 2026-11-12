script=<script_dir>

singularity exec \
--cleanenv \
--bind $HOME \
--bind /project/parkercwlab \
$HOME/images/gcc_14.3.0-trixie.sif \
bash $script


