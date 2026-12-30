# bindgen needs libclang and, given separately, the headers that come with it
export LIBCLANG_PATH="$CONDA_PREFIX/lib"
export BINDGEN_EXTRA_CLANG_ARGS="-I$(find "$CONDA_PREFIX/lib/clang" -maxdepth 2 -type d -name include | sort | tail -1)"
# let the binaries find the shared libraries of the environment, OpenBLAS among them
export RUSTFLAGS="${RUSTFLAGS:-} -C link-arg=-Wl,-rpath,$CONDA_PREFIX/lib"
