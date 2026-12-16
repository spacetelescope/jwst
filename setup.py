import sys
import sysconfig

import numpy as np
from setuptools import Extension, setup

BEFORE_PYTHON_315 = sys.version_info < (3, 15, 0, "final", 0)
WITH_LIMITED_API = sys.version_info >= (3, 12, 0, "final", 0) and not (
    BEFORE_PYTHON_315 and bool(sysconfig.get_config_var("Py_GIL_DISABLED"))
)


cfg = {
    "include_dirs": [np.get_include(), "jwst/lib/src"],
    "define_macros": [("NUMPY", "1")],
    "libraries": [],
    "extra_compile_args": [],
}
SETUPTOOLS_OPTIONS = {}

if WITH_LIMITED_API:
    cfg["define_macros"].append(
        (
            "Py_LIMITED_API",
            0x030C0000  # PY_VERSION_HEX for 3.12
            if BEFORE_PYTHON_315
            else 0x030F0000,  # PY_VERSION_HEX for 3.15
        )
    )
    cfg["py_limited_api"] = True
    SETUPTOOLS_OPTIONS["bdist_wheel"] = {
        "py_limited_api": "cp312" if BEFORE_PYTHON_315 else "cp315"
    }

if sys.platform == "win32":
    cfg["define_macros"].extend(
        [
            ("WIN32", None),
            ("__STDC__", "1"),
            ("_CRT_SECURE_NO_WARNINGS", None),
        ]
    )
else:
    cfg["libraries"].append("m")
    cfg["extra_compile_args"] = [
        "-std=c11",
        "-O3",
        "-Wall",
        "-Wextra",
        "-Werror",
        "-Wpedantic",
        "-Wno-unused-parameter",
        "-Wundef",
        # Extra flags for stricter warnings can be enabled if needed
        # "-Wconversion",
        # "-Wsign-conversion",
        # "-Wcast-qual",
        # "-Wcast-align",
        # "-Wshadow",
        # "-Wstrict-prototypes",
        # "-Wmissing-prototypes",
    ]

setup(
    # importing these extension modules is tested in `.github/workflows/build.yml`;
    # when adding new modules here, make sure to add them to the `test_command` entry there
    ext_modules=[
        Extension(
            "jwst.lib.winclip",
            ["jwst/lib/src/winclip.c"],
            **cfg,
        ),
        Extension(
            "jwst.cube_build.cube_match_internal",
            [
                "jwst/cube_build/src/cube_match_internal.c",
                "jwst/cube_build/src/cube_utils.c",
            ],
            **cfg,
        ),
        Extension(
            "jwst.cube_build.cube_match_sky_pointcloud",
            [
                "jwst/cube_build/src/cube_match_sky_pointcloud.c",
                "jwst/cube_build/src/cube_utils.c",
            ],
            **cfg,
        ),
        Extension(
            "jwst.cube_build.cube_match_sky_driz",
            [
                "jwst/cube_build/src/cube_match_sky_driz.c",
                "jwst/cube_build/src/cube_utils.c",
            ],
            **cfg,
        ),
        Extension(
            "jwst.cube_build.blot_median",
            ["jwst/cube_build/src/blot_median.c"],
            **cfg,
        ),
        Extension(
            "jwst.straylight.calc_xart",
            ["jwst/straylight/src/calc_xart.c"],
            **cfg,
        ),
    ],
    options=SETUPTOOLS_OPTIONS,
)
