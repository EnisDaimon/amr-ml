"""amrml — antimicrobial resistance prediction from bacterial genomes.

The package is organised to mirror the pipeline stages found in the numbered
top-level directories of the repository:

``01_fetch``      :mod:`amrml.bvbrc`, :mod:`amrml.qc`
``02_annotate``   :mod:`amrml.annotate`
``03_features``   :mod:`amrml.features`, :mod:`amrml.kmers`, :mod:`amrml.population`
``04_model``      :mod:`amrml.models`, :mod:`amrml.cv`, :mod:`amrml.evaluate`
``05_interpret``  :mod:`amrml.interpret`
``06_report``     :mod:`amrml.report`
"""

__version__ = "0.1.0"

__all__ = ["__version__"]
