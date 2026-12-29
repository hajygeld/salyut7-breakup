# Simulating the Destruction of Salyut-7 in Python

This project is my independent simulation of a scenario in which the Soviet Union shoots down its own space station, Salyut-7, on June 6th, 1985. The station breaks into 8,577 fragments of 10 cm or larger, and the code follows every one of them for 180 days.

The idea comes from the 2017 film *Salyut-7*, in which a Soviet official threatens to shoot the station down with a missile and is warned that the debris would cost humanity access to space for at least ten years. I built this simulation to answer the following question: what would actually happen to the debris?

The answer is that most of it falls back into the atmosphere. About a quarter of the fragments reenter within the first orbit, and fewer than one in ten are still in orbit after 180 days.

![Salyut-7 at the moment of impact](docs/strike.jpg)

None of this happened. The crew of Soyuz T-13, Vladimir Dzhanibekov and Viktor Savinykh, docked with the station on June 8th, 1985 and brought it back to life. The interceptor is hypothetical as well. It weighs 50 kg, carries no explosives and hits the station at a closing speed of 7.5 km/s.

## Results

I ran the breakup 40 times with different random draws.

| Quantity | Result |
|---|---:|
| Fragments of 10 cm or larger | 8,577 |
| Reentered within the first orbit | about a quarter |
| Still in orbit after 180 days, median of 40 runs | **752** |
| Still in orbit after 180 days, range of 40 runs | 681 to 809 |
| Still in orbit after 180 days, typical run with 20% more or 20% less drag | 613 to 966 |

The last two rows describe different things. The first range covers the random draws, while the second one shows how much a single run changes with the strength of the drag. Drag is therefore a larger source of uncertainty than chance.

The first orbit refers to one orbital period of the intact station, which is 91.7 minutes.

![Fragments still in orbit over 180 days in a typical run](docs/decay.png)

The figure shows a typical run. It begins at 8,571 because six fragments leave the station faster than escape speed. Two of them are thrown towards Earth and reach the atmosphere within minutes, while the other four never return.

About two thirds of the fragments are gone within a month because the station was orbiting at an altitude of only 357 km. That does not mean that the shootdown would have been harmless, and I do not use this result to confirm or reject the film's claim of ten years. The simulation covers 180 days, only counts fragments of 10 cm or larger and does not include collisions with other satellites.

## Installation

Python 3.11 or later is required. A GPU is not needed.

```bash
python -m pip install -e ".[plots]"
```

## Running the simulation

The following command simulates one typical run and prints the results. It takes about two minutes on an 8-core AMD Ryzen 7 9800X3D and longer on a processor with fewer cores.

```bash
python -m breakup run
```

The random seed and the strength of the drag can be changed, and the figures can be saved to a folder:

```bash
python -m breakup run --seed 12 --drag 0.8
python -m breakup run --plot figures
```

To repeat the 40 runs from the table, use the first command below. The second one repeats the 20 runs of the earlier method, which is described under Important Observation.

```bash
python -m breakup ensemble
python -m breakup ensemble --unbalanced
```

My own runs are stored in `breakup/data`, while new ones are saved to the current folder. The air density table can also be calculated again, which requires one more package:

```bash
python -m pip install -e ".[atmosphere]"
python -m breakup atmosphere
```

The `ensemble` and `atmosphere` commands will not replace an existing file. The `--plot` option does replace earlier figures.

## What the code does

The simulation consists of the following six steps:

1. **Impact energy.** The interceptor delivers 71 J for every gram of the station. NASA's breakup model considers a collision to be catastrophic above 40 J/g, so the entire station breaks apart.
2. **Fragments** (`sbm.py`). The number of fragments, their sizes, their area-to-mass ratios and their ejection speeds come from the NASA Standard Breakup Model, with the changes that are listed below.
3. **Mass and momentum** (`fragments.py`). The fragments have to add up to the combined mass of the station and the interceptor, as well as to the momentum that the interceptor brought in.
4. **Orbits** (`propagate.py`). Every fragment is integrated separately with an 8th-order Runge-Kutta method. The forces are gravity, the oblateness of the Earth (J2) and atmospheric drag.
5. **Atmosphere** (`atmosphere.py`). The air density comes from the NRLMSISE-00 atmospheric model and the solar and geomagnetic activity that was measured on each day of 1985. It is averaged over the latitudes and local times along the orbit.
6. **Reentry.** A fragment has reentered once it is within 100 km of the Earth's equatorial radius. Since the Earth is flattened, this corresponds to about 113 km above the ground at the highest latitudes that the orbit reaches.

### Changes to NASA's model

- NASA's model applies its size distribution to fragments of up to about 1 m and assigns the remaining mass to a few large pieces. I apply the distribution up to 16 m, which is the length of the station. Pieces of 1 m or larger carry about half of the mass in the typical run.
- All of the masses are scaled by up to 2% such that the total is exact.
- Fragments between 1 mm and 10 cm are not followed. A weighted sample of 200,000 represents about 22.5 million of them so that the mass and momentum are complete. I assume that 35% of this sample is thrown forward, along the path of the interceptor.
- A random draw is rejected if its fragments carry more energy than the impact supplies.

## Important Observation

My first version left 824 fragments in orbit, but other random draws with the same method left anywhere from 598 to 1,487. That is far too wide. If each fragment had an independent chance of about one in ten of staying in orbit, the result would only vary by about 30 from one run to the next.

The cause was the way in which I conserved momentum. Random fragments never balance exactly, so I removed the remaining momentum by shifting the velocity of every fragment equally. That remainder is determined by a few pieces that weigh hundreds of kilograms, and correcting for it pushed all of the small fragments by up to 37 m/s. Across 20 runs, every additional m/s along the orbit left about 24 more fragments in orbit. The size of this shift tracked 96% of the variation between runs.

The current version only accepts a draw if its masses need to be scaled by less than 2% and its momentum is within 2 m/s before any correction. The results now vary by about as much as chance would suggest.

![Results with the earlier method and with the current method](docs/spread.png)

## Limits

- **The result is sensitive to drag.** The typical run ends with 754 fragments. With 20% less drag it ends with 966, and with 20% more drag it ends with 613. I chose 20% to show the effect, and it is not a measured uncertainty. I have not varied the other assumptions in the same way.
- **The breakup model is used outside of its usual range.** The station weighs about 20 tonnes, which is far more than the satellites that the model was calibrated on. The model also does not say which part of the station each fragment came from.
- **The simulation has not been compared with a real breakup.** The tests cover the numerical methods and the conservation laws. They do not show that the prediction itself is correct.
- **Several effects are not included.** These are the difference in air density between day and night, solar radiation pressure, the tumbling of fragments and collisions between them.
- **The solar activity is a daily value.** Its timing is therefore uncertain by about half a day. Shifting it by that amount did not change the final count in the two runs that I tested.
- **The time and place of the strike are my own choice.** The mass and the circular orbit of the station are rounded from the real values of 19,824 kg and 356 x 359 km.

## Tests

```bash
python -m pip install -e ".[dev,plots,atmosphere]"
python -m pytest
python -m pytest -m slow
```

The first test command takes about a minute. The second one simulates the full 180 days twice and checks the published result.

The integrator is compared with SciPy, for which I wrote the forces separately. The two agree to within 5 m after six hours for three fragments with different amounts of drag. This comparison is not fully independent because both sides use the same integration method and the same air density table. Without drag, energy is conserved to one part in a billion over 30 days. The steepest reentries occur on the first day, for which steps of 60 s and 5 s give the same outcome for all 8,577 fragments. The tests also cover the conservation of mass and momentum, the size distribution, the command line and the saved files.

I produced the published results with Python 3.12, NumPy 2.5, SciPy 1.18, Numba 0.68 and pymsis 0.13.

## References

- Johnson, N. L. et al., *NASA's New Breakup Model of EVOLVE 4.0*, Advances in Space Research, 28(9), 2001.
- Liou, J.-C., [*Orbital Debris Modeling*](https://ntrs.nasa.gov/api/citations/20120003286/downloads/20120003286.pdf), NASA, 2012. This is the source of the 40 J/g threshold.
- [LUCA2](https://conference.sdo.esoc.esa.int/proceedings/sdc7/paper/354/SDC7-paper354.pdf), ESA Space Debris Conference, 2017. This is the source for fragments between 8 and 11 cm and for the area of the smallest fragments.
- Picone, J. M. et al., [*NRLMSISE-00 Empirical Model of the Atmosphere*](https://doi.org/10.1029/2002JA009430), Journal of Geophysical Research, 107(A12), 2002. The code uses it through [pymsis](https://swxtrec.github.io/pymsis/).
- Matzka, J. et al., [Geomagnetic Kp index](https://doi.org/10.5880/Kp.0001), GFZ Potsdam, CC BY 4.0. The F10.7 solar flux was measured by the Dominion Radio Astrophysical Observatory and Natural Resources Canada. Both are taken from [GFZ's long-term file](https://kp.gfz.de/fileadmin/files_for_gfz_cms/Kp_ap_Ap_SN_F107_since_1932.txt), and the values for 1985 are stored in `breakup/data/space_weather_1985.csv`.

I rendered the image of the impact in Blender. It illustrates the breakup and is not an output of this code. The Earth in the background is NASA photograph ISS020-E-024040.

This project represents independent work and does not imply affiliation with or endorsement by NASA.

## License

The code is distributed under the MIT License. See `LICENSE` for more information. The data and the NASA photograph remain under their own terms.

## Author

Ata (Hajymyrat) Geldimuradov
