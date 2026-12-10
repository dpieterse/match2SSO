# Match2SSO
Python code to match **single** telescope detections to **known solar system objects** based on their **position**. To keep the matching accurate, only **known objects with small orbital uncertainties** (based on in-orbit runoff) are used in the matching. Asteroid matching is done by default. Comet matching is only done when ```include_comets = True``` (in the settings file).

_Match2SSO_ was created for the [MeerLICHT](http://www.meerlicht.uct.ac.za/) & [BlackGEM](https://astro.ru.nl/blackgem/) telescopes. The code is available as a Python script. It's compatible with MeerLICHT's image processing software (_BlackBOX_ & _ZOGY_) version 1.0.0 and up. Telescope specific parameters are specified in the settings file, so the code should be relatively easy to adapt to run on the data from other telescopes.

_Match2SSO_ makes grateful use of the [_lunar_](https://github.com/Bill-Gray/lunar) and [_jpl_eph_](https://github.com/Bill-Gray/jpl_eph) repositories that were written by Bill Gray under Project Pluto. The core of _Match2SSO_ is [_astcheck_](https://www.projectpluto.com/astcheck.htm): a C++ script in the _lunar_ repository that matches detections to known solar system objects.


## Installation
- Install Python (code was tested on Python 3.8.10) and C++ 
- Create a new (software) folder to house repositories and files needed by _Match2SSO_
- Clone Bill Gray's _lunar_ repository to a software folder (https://github.com/Bill-Gray/lunar) and build the library & executables as described in this repository's README file. Also build _integrat_ by running ```make integrat```.
- Add the _lunar_ folder to PATH in your bash file
- Clone Bill Gray's _jpl_eph_ repository to the software folder (https://github.com/Bill-Gray/jpl_eph) and build the library & executables as described in this repository's README file.
- Clone the _Match2SSO_ repository (preferably to the software folder).
- Download JPL's DE ephemeris file to the software folder. (https://ssd.jpl.nasa.gov/ftp/eph/planets/Linux/)
- Download MPC's Observatory codes list to the software folder. (https://www.minorplanetcenter.net/iau/lists/ObsCodes.html)
- Adjust the settings in set_match2SSO.py to use the paths and parameters corresponding to your telescope, user and system.

## Input & output files
#### Input
_Match2SSO_ runs on a FITS catalogue of detections. For MeerLICHT & BlackGEM, it is best run on the transient catalogues that were produced after difference imaging. This will limit the number of matches to known stars, something match2SSO does not perform checks on.

Other input files that the software needs are mentioned above under "Installation".
In addition, _Match2SSO_ uses MPCORB.DAT (MPC's asteroid database) and COMET.ELEMENTS (JPL's comet database), but these are downloaded when running the script and hence do not need to be pre-downloaded.

#### Output
- Solar Sytem Object (SSO) catalogue containing the matches between detections and known solar system objects (__sso.fits_). SSO catalogue columns and header keywords are listed here: https://www.overleaf.com/read/zrhqwcbkfqns
- Prediction catalogue containing the solar system objects that are predicted to be in the FOV during the observation (__sso_predict.fits_). Prediction catalogue columns and header keywords are listed in the overleaf document mentioned above. Prediction catalogues are only made if ```--savepredictions True```.
- MPC report (__sso_report.txt_), to allow easy reporting of all detections of known solar system objects to the Minor Planet Center. MPC reports are created if ```--makereports True```, but are **not** automatically sent to the MPC.


## Running Match2SSO
Run the _match2SSO.py_ script from the command line. It can be run in three modes:
- Day mode: needs to be executed once before the start of an observing night, to allow the night mode to be run in real-time during that night. Allows speedy and parallelized processing in night mode.
- Night mode: run during the observing run (in real time) on a single detection catalogue. Needs the products made during the day mode.
- Historic mode: run _Match2SSO_ on existing data. This mode executes both the day-mode steps, as well as the night-mode steps.

More details on these modes are listed under "Code description" below.


### Main command line parameters:
- ```--mode``` day / night / historic. Default is historic.
- ```--catalog``` Name of detection catalogue (including file path) to run the matching on.
- ```--date``` Run _Match2SSO_ on all detection catalogues corresponding to this observing night.
- ```--catlist``` Run _Match2SSO_ on all detection catalogues listed in this file.

Allowed combinations of the above-mentioned parameters are:
- Day mode
- Day mode + date
- Night mode + catalog
- Historic mode + catalog
- Historic mode + date
- Historic mode + catlist


### Other command line parameters:
- ```--telescope``` (Abbreviated) telescope name. Allows dictionaries in the settings file _set_match2SSO.py_ with different parameter values for different telescopes. Default is ML1 (for MeerLICHT data).
- ```--logname``` Name of the log file
- ```--redownload``` Boolean to indicate whether previously downloaded versions of the MPC asteroid database and JPL comet database may be used, or whether a new version is to be downloaded. Default is True. If redownload is False, by default the most recently downloaded known objects database will be used.
- ```--quick``` Boolean which is only relevant when ```--redownload False```. Instead of using the most recently downloaded known objects database, with ```--quick True```, the database with the reference epoch closest to the observation epoch is used. This speeds up the integration step (step 4 in the day/hist mode, see below). But beware: the database used may not include the latest orbits and objects. Default is False.
- ```--savepredictions``` Boolean to indicate whether prediction catalogues need to be made. (See *output* section above.) Default is False.
- ```--makereports``` Boolean to indicate whether MPC reports should be created for all SSO detections. (See *output* section above.) Default is True. Reports are never automatically submitted to the MPC.
- ```--overwrite``` Boolean to indicate whether files may be overwritten. Default is False.

### Multi-processing
The integration of the known objects catalogue (in the day / historic mode) is the step that takes the longest. Multi-processing is used to speed this step up, so having more CPUs available and having SLURM_CPUS_PER_TASK set will speed up the integration.
 
Although multi-processing was not implemented within the rest of the code, efforts have been made to allow calling the code multiple times in parallel.
- **Night mode:** runs independently on a single catalogue. The steps in the code that make parallelization impossible have been moved to the day mode. Prepare for the night mode by running the day mode once before the start of an observing night. The night mode can be called in parallel for single catalogues of the same night without issues. 
- **Historic mode:** parallelization is only possible for data that was not taken on the same night. Multiple nights can be processed in parallel easily by running the historic mode on those nights individually.


## Code description
![Click here for a flow chart of Match2SSO.](https://github.com/dpieterse/match2SSO/blob/master/match2SSO_flow.png?raw=true)

The steps _Match2SSO_ performs in the different modes are:
- **Day mode**
    1. Creates a run directory (named after the observing night) in preparation of the nightly processing.
    2. [_Optional_] Downloads asteroid and comet databases to the tmp folder. If step is skipped with ```--redownload False```, an existing database version is used.
    3. Combines the comet and asteroid databases into a SOF-formatted known objects database.
    4. Integrates the known objects database to UTC midnight of the observation night
    5. Rejects asteroids and comets with a large orbital runoff (uncertain orbits) and saves the database to the run directory.
    6. Creates symbolic links in the run directory to the used database and the observatory codes list.
    7. Runs astcheck on a fake detection in order to create the CHK files that astcheck will need for faster / parallel processing when running on observations. 
    8. Removes the fake detection in- & output (but not the CHK files!).
    (Products of steps 1-4 are saved to the tmp folder, those of steps 5-7 to the run directory.)
- **Night mode**
    1. Converts the detection catalogue into an MPC-formatted text file.
    2. Runs astcheck on the central coordinates of the observation, to make predictions on the known solar system objects in the FOV. The number of bright SSOs in the FOV will later be written to the header of the SSO catalogue.
    3. [_Optional_] Makes a prediction catalogue of the known solar system objects in the FOV during the observation.
    4. Runs astcheck on the MPC-formatted text file, to find matches between the detections and known solar system objects. 
    5. Makes an SSO catalogue containing the matches.
    6. [_Optional_] Makes an MPC report of the matches.
- **Historic mode**<br/> Runs on a single detection catalogue (observation), a night of observations or a list of observations. The observations are grouped and processed per observing night. The historic mode:
    1. Creates a run directory per observation night
    2. [_Optional_] Downloads asteroid and comet databases to the tmp folder. If step is skipped with ```--redownload False```, an existing database version is used.
    3. Combines the comet and integrated asteroid databases into a SOF-formatted known objects database.
    4. Integrates the asteroid database to UTC midnight of the observation night.
    5. Rejects asteroids and comets with a large orbital runoff (uncertain orbits) and saves the database to the run directory.
    6. Creates symbolic links in the run directory to the used database and the observatory codes list.
    7. Run the matching per detection catalogue:<br/>
          a. Converts the detection catalogue into an MPC-formatted text file.
          <br/>b. Runs astcheck on the central coordinates of the observation, to make predictions on the known solar system objects in the FOV. The number of bright SSOs in the FOV will later be written to the header of the SSO catalogue.
          <br/>c. [_Optional_] Makes a prediction catalogue of the known solar system objects in the FOV during the observation.
          <br/>d. Runs astcheck on the MPC-formatted text file, to find matches between the detections and known solar system objects. 
          <br/>e. Makes an SSO catalogue containing the matches.
          <br/>f. [_Optional_] Makes an MPC report of the matches.<br/>

## License
Copyright 2022 Dani&euml;lle Pieterse

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
