# PhysTwin

PhysTwin is a modified [BioGears®](https://github.com/BioGearsEngine/core) physiology engine for **non-clinical scenarios**: exercise, cold face test, acute stress and sleep. Exercise heart-rate kinetics are personalized from recorded data, and the engine runs in real time behind a browser UI.

Developed in the MSc thesis *Human physiological simulator: Towards a personalized digital-twin human simulator for different scenarios* (Lucas Teixeira, Engineering Physics).

## What changed from BioGears

| Component | Change |
|---|---|
| `Nervous.cpp` | HR rise (first order, rate `k_rise`) and bi-exponential recovery (`tau1`, `tau2`, `a1_frac`, `a2_frac`) read from `exercise_params_active.cfg`. Without it, the original BioGears values are used (`k = 0.025 s⁻¹`, `tau1 ≈ tau2 ≈ 76 s`). |
| `Energy.cpp`, `Nervous.cpp` | Exercise intensity as a fraction of VO₂ reserve, from `exercise_vo2_params.cfg`. |
| `projects/howto/RealTimeUI` | Real-time driver (engine at 50 Hz) with a web UI: patient selection, exercise/run/cycle, stress, cold face test, sleep, meals, 24 h diary, CSV log, MQTT. |
| `exercise_params/CfgParameters.py` | Builds a patient's `.cfg` from a database of recorded sessions. |

## Requirements

- BioGears build dependencies (CMake ≥ 3.20, C++ compiler, Eigen3, Xerces-C, CodeSynthesis XSD): follow the [BioGears wiki](https://github.com/BioGearsEngine/core/wiki).
- [Ninja](https://ninja-build.org/).
- For `CfgParameters.py` only: Python ≥ 3.10 and `pip install numpy pandas scipy scikit-learn matplotlib`.

## Build and run

First time, from the repository root:

```bash
mkdir build && cd build
cmake -G "Ninja" -DCMAKE_INSTALL_PREFIX=/opt/biogears/usr \
      -DCMAKE_PREFIX_PATH='/usr/local/opt' \
      -DBiogears_BUILD_HOWTOS=ON \
      ..
ninja howto-realtimeui
cd outputs/Release/bin
./howto-realtimeui
```

Then open **http://localhost:8000** in your browser.

`CMAKE_PREFIX_PATH` is where the dependencies are installed (`/usr/local/opt` for Homebrew on Intel Macs, `/opt/homebrew/opt` on Apple Silicon).
Later runs: `cd build/outputs/Release/bin && ./howto-realtimeui` (rebuild with `ninja howto-realtimeui` after code changes).

## Personalized exercise parameters

```bash
cd exercise_params
python3 CfgParameters.py
```

The script asks for the database path, the target patient (age, sex, weight, height, optional fat/muscle %) and the search tolerances (default ±10 yr, ±15 kg, ±15 cm). It selects similar subjects, fits their heart-rate kinetics and writes to `exercise_params/`:

- `exercise_params_active_<Sex>_<age>yr_<weight>kg.cfg`: engine parameters (cohort median)
- `biogears_params_<sex>_<age>yr_<weight>kg.json` (optional): all extracted parameters.

If no subject matches, the tolerances are doubled and the sex filter is dropped; this is recorded in the `.cfg` header.

**Database** (SQLite, not distributed):

| Table | Columns |
|---|---|
| `SUBJECT` | `patient_id, age, height, weight, sex, fat_percentage, muscle_percentage` |
| `DATA_TYPE` | `sensor_id, name, unit` |
| `SESSION` | `session_id, patient_id, sensor_id, activity, value, timestamp` (s) |

The fits use the activities `Baseline` (resting HR) and `high exercise` (HR max and rise). The HR sensor name must contain `heart`.

**Loading a `.cfg` in the engine.** The engine reads `exercise_params_active.cfg` and `exercise_vo2_params.cfg` from its working directory, once per run:

```bash
cp exercise_params/exercise_params_active_Male_44_Normal.cfg build/outputs/Release/bin/exercise_params_active.cfg
cp exercise_vo2_params.cfg build/outputs/Release/bin/
```

Restart `howto-realtimeui` after replacing the file. If a file is missing, the original BioGears values are used.

## Repository layout (PhysTwin additions)

```
exercise_params/                 CfgParameters.py and generated .cfg files
exercise_vo2_params.cfg          VO2 parameters read by the engine
projects/howto/RealTimeUI/       real-time driver and web UI
projects/biogears/libBiogears/   engine (modified Nervous.cpp, Energy.cpp)
share/data/patients/             patient definitions (.xml) listed in the UI
```

## License and citation

Apache 2.0 (`LICENSE.txt`), as BioGears. If you use this work, please also cite BioGears: [doi:10.21105/joss.02645](https://doi.org/10.21105/joss.02645).