from pathlib import Path

from setuptools import Extension, setup

vendor = Path("vendor/fstlib")
fst = vendor / "lib/fst"
table = vendor / "lib/fsttable"
lz4 = vendor / "ext/lz4"
zstd = vendor / "ext/zstd"

if not (fst / "interface/fststore.cpp").is_file():
    raise RuntimeError("Run git submodule update --init before building geneset.")

sources = [Path("src/geneset/_fst.cpp"), table / "fsttable.cpp", lz4 / "lz4.c"]
sources += sorted(fst.glob("*/*.cpp"))
for group in ("common", "compress", "decompress", "dictBuilder"):
    sources += sorted((zstd / group).glob("*.c"))

setup(
    package_dir={"": "src"},
    packages=["geneset"],
    ext_modules=[
        Extension(
            "geneset._fst",
            sources=list(map(str, sources)),
            include_dirs=list(map(str, [fst, table, lz4, zstd, zstd / "common"])),
            define_macros=[("ZSTD_DISABLE_ASM", "1")],
            language="c++",
        ),
    ],
    license_files=["LICENSE", "vendor/fstlib/LICENSE", "vendor/fstlib/ext/*/LICENSE"],
)
