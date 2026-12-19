source /opt/rh/gcc-toolset-13/enable
export PATH=/home/memzfs_projects/GPUDPO/jsliang/OpenROAD-deps/bin:$PATH
cmake --build build -j64 --target openroad
