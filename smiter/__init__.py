"""Top-level package for SMITER."""

__author__ = """Manuel Kösters"""
__email__ = "manuel.koesters@dcb.unibe.ch"

import os
import sys
import tempfile
from importlib.metadata import version as _version

from loguru import logger

import smiter.synthetic_mzml

__version__ = _version("smiter")

config = {
    "handlers": [
        {"sink": sys.stdout, "level": "INFO"},
        {
            "sink": os.path.join(tempfile.gettempdir(), "smiter.log"),
            "compression": "gz",
            "rotation": "100 MB",
            "level": "DEBUG",
            "backtrace": True,
        },
    ],
}
logger.configure(**config)
