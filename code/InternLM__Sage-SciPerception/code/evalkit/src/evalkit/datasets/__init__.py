"""Registered evaluation datasets: one module per upstream dataset or suite, each task listed here by ID."""

from typing import Any

from evalkit.datasets.atom3d import Atom3dPsr
from evalkit.datasets.base import EvalDataset
from evalkit.datasets.beacon import BeaconNcRna
from evalkit.datasets.gue import GueSplice
from evalkit.datasets.hpancreas import HPancreas
from evalkit.datasets.llm4mat import Llm4MatJarvis
from evalkit.datasets.mpbind import MpbindBa1
from evalkit.datasets.qm9s import Qm9sAllSpectra
from evalkit.datasets.scits import ScitsNeu06, ScitsPhu01
from evalkit.datasets.simxrd import SimXrdOl

DATASETS: dict[str, EvalDataset[Any]] = {
    dataset.name: dataset
    for dataset in (
        ScitsNeu06(),
        ScitsPhu01(),
        Llm4MatJarvis(),
        Qm9sAllSpectra(),
        Atom3dPsr(),
        GueSplice(),
        BeaconNcRna(),
        MpbindBa1(),
        SimXrdOl(),
        HPancreas(),
    )
}
