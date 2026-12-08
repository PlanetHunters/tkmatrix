<p align="center">
  <img width="400px" src="https://github.com/martindevora/tkmatrix/blob/master/images/matrix.jpg?raw=true">
</p>

# MATRIX ToolKit
ToolKit for Multi-phAse Transits Recovery from Injected eXoplanets

MATRIX is an injection-recovery software prepared to create grids of scenarios with a set of periods, radii and epochs
of synthetic transiting exoplanet signals in a provided light curve. The typical injection-recovery execution has
consisted in the usage of 2 dimensional scenarios, where only one epoch (random or hardcoded) was used for each period
and radius. Even though this is a fair approach when the computational power is very limited, this reduces the accuracy
of the experiment as the recoverability might vary depending on the transit epoch and hence, the places where the
transits would appear in the curve. E.g: A transit would be clearly recovered falling in a quite region of the curve
but not easy to recover when it happened close to a flare or a curve gap. A multi-phase analysis can now be done with
MATRIX easily by only setting a few parameters in a configuration file and running one line of code.

Just execute the command below this text. Take into accont that the `user-properties.yaml` file needs to include 
several mandatory options. Please refer to the example files under the 
[example](https://github.com/PlanetHunters/tkmatrix/tree/master/examples/TOI-2257/matrix_properties.yaml) directory.

`python3 -m tkmatrix --properties user-properties.yaml`

It needs Python 3.11 or newer, `gcc` and `gfortran` (the eclipsing binary model `ellc` is built at install time) and, to get the
light curve of the star, internet access to MAST. `pip install tkmatrix`, or clone with `git clone --recurse-submodules` (the radial
velocity engine, `tkmatrix/ravex`, is a submodule). If your agent is going to run it, give it
[docs/AGENTS_USER.md](docs/AGENTS_USER.md).

The TLS recovery can run on an NVIDIA GPU (`SEARCH_ENGINE: 'gpu'`); install the CuPy build of your CUDA version first,
e.g. `pip install cupy-cuda13x`.

For the complete set of properties available for use please look at the root 
[properties.yaml](https://github.com/PlanetHunters/tkmatrix/tree/master/tkmatrix/properties.yaml)


## By-products
* a_tls_report.csv: A file containing a csv formatted output given the orbital period, the radius and the epoch besides the outputs with found status, SNR and SDE of the results.
* inj-rec.png: An automatically generated map of the recovery from the csv report (`inj-rec-rv.png` for the radial velocities). You are free to build your own plot from the report if you feel like the one provided by MATRIX is not good enough for your purposes.
* RV injection and recovery: The `RV` properties block runs the same analysis on radial velocities, using [ravex](https://github.com/franpoz/ravex) as its engine. The periodogram search is weighted by `rv_err`, so recovery rates may differ from earlier versions, especially when the errors underestimate the real scatter. The search starts at `MIN_PERIOD_SEARCH` and a signal counts as found within `PERIOD_MATCH_TOLERANCE` of the injected period. Both can be set in the `RV` block, and default to the global values. The peak must also have a false alarm probability below `RV.FAP_THRESHOLD`, 0.01 by default, as in ravex. A value above 1 disables this check. `a_rv_report.csv` gives the probability in its `fap` column. The RV file needs the columns `bjd`, `rv` and `rv_err`. When working from a git checkout, run `git submodule update --init --recursive` to get ravex.
* Injected curves (csv files): In case you want to study the injected curves generated for the recovery, you can set a flag to the tool so that it keeps the files after it finishes. If you don't provide that flag, the files will be removed at the end of the execution.


## Citation
We are planning to write a scientific paper based on the usage of MATRIX. In the meantime, we encourage the users to cite the Software DOI in their research:
```
@MISC{2022zndo...6570831D,
       author = {{D{\'e}vora-Pajares}, Mart{\'\i}n and {Pozuelos}, Francisco J.},
        title = "{MATRIX: Multi-phAse Transits Recovery from Injected eXoplanets}",
     keywords = {exoplanets, transits, injection \& recovery, python},
 howpublished = {Zenodo},
         year = 2022,
        month = may,
          eid = {10.5281/zenodo.6570831},
          doi = {10.5281/zenodo.6570831},
      version = {0.3.17},
    publisher = {Zenodo},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2022zndo...6570831D},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

## Documentation
For more information please visit [https://tkmatrix.readthedocs.io/](https://tkmatrix.readthedocs.io/). 
