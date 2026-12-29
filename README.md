# What if Salyut 7 had been shot down?

In the 2017 film *Salyut 7*, a Soviet official threatens to shoot down his own country's dead
space station, and is warned that the debris would cost everyone access to space for at least
ten years. This project simulates that breakup and follows the debris for 180 days.

![The station at the moment of impact](docs/strike.jpg)

It never happened. The real Salyut 7 was repaired in June 1985 by the crew of Soyuz T-13. The
interceptor here is hypothetical: 50 kg, no explosives, 7.5 km/s closing speed.

## Result

| | |
|---|---:|
| Fragments of 10 cm or larger | 8,577 |
| Back in the atmosphere within the first orbit | about a quarter |
| Still in orbit after 180 days, median of 40 runs | **752** |
| Range of those 40 runs | 681 to 809 |

![Fragments still in orbit over 180 days, for one run](docs/decay.png)

About two thirds of the debris is gone within a month, because the station was low, at 357 km. That
does not make the shootdown harmless, and it does not settle the film's ten years. The model covers
180 days, counts only fragments of 10 cm or larger, and leaves out collisions with other satellites.

The curve starts at 8,571 because six fragments leave faster than escape speed. Two of those are
thrown towards the Earth and hit the atmosphere within minutes. The other four are gone for good.

"First orbit" means one orbital period of the intact station, 91.7 minutes.

## Run it

```
pip install -e ".[plots,dev]"
python -m breakup run
```

This takes a few minutes and prints the counts for one typical run. Other options:

```
python -m breakup run --seed 12 --drag 0.8          another random draw, with 20% less drag
python -m breakup run --plot figures                save both figures in a folder
python -m breakup ensemble                          the 40 runs behind the table
python -m breakup ensemble --unbalanced --runs 20   the comparison described below
pytest                                              checks, about a minute
pytest -m slow                                      the full 180-day run, twice
```

The published runs are in `breakup/data`. New ones are saved to the current folder. Rebuilding the
air density table with `python -m breakup atmosphere` also needs `pip install -e ".[atmosphere]"`.
Neither command replaces an existing file, but `--plot` does replace earlier figures.

Python 3.11 or later. No GPU needed.

## How it works

1. **Does it break up?** The impact brings 71 J for every gram of station. NASA's breakup model
   treats anything above 40 J/g as a catastrophic collision.
2. **Fragments** (`sbm.py`). The NASA Standard Breakup Model gives the number of fragments, their
   sizes, their area-to-mass ratios and their ejection speeds. I use a modified version, described
   below.
3. **Mass and momentum** (`fragments.py`). The fragments must add up to the mass of the station
   and interceptor, and to the momentum the interceptor brought in.
4. **Orbits** (`propagate.py`). Each fragment is integrated separately with gravity, the Earth's
   oblateness (J2) and drag, using an 8th-order Runge-Kutta method.
5. **Air density** (`atmosphere.py`). NRLMSISE-00, driven by the solar and geomagnetic activity
   measured on each day of 1985, averaged over the latitudes and local times along the orbit.
6. **Reentry.** A fragment is counted out when it comes within 100 km of the Earth's equatorial
   radius. Because the Earth is flattened, that is about 113 km above the ground at the highest
   latitudes the orbit reaches.

### Where it departs from NASA's model

- NASA's model uses its size law for fragments up to about 1 m, and accounts for the rest of the mass
  with a few large remnants. I use the size law up to 16 m, the length of the station. In the
  typical run, pieces of 1 m or more carry about half of the mass.
- All masses are then scaled by up to 2% so that the total is exact.
- Fragments between 1 mm and 10 cm are not tracked. A weighted sample of 200,000 stands in for about
  22.5 million of them, so that mass and momentum are complete. I assume 35% of it is thrown
  forward, along the interceptor's path.
- Draws are filtered so that the ejected fragments never carry more energy than the impact supplies.

## A mistake worth describing

The first version gave 824 survivors for one random draw and anything from about 600 to 1,500 for
others. That is far more than chance alone suggests: if each fragment had an independent chance of
about one in ten, the count would vary by about 30.

Random fragments never balance exactly, and I removed the leftover momentum by shifting all of them
equally. That leftover comes from a few pieces weighing hundreds of kilograms, and it pushed every
small fragment by up to 30 m/s. Across 20 runs, the number of survivors rose by about 24 for every
m/s of shift along the orbit, and that shift alone tracked 96% of the variation.

Now a draw is kept only if its masses need scaling by less than 2% and its momentum is within 2 m/s
before any correction. The spread fell to what chance suggests.

![Results before and after the fix](docs/spread.png)

## What it does not tell you

- **Air drag matters a lot.** With 20% less drag the typical run ends at 966 fragments, with 20% more
  at 613. The range in the table covers random variation only. I have not varied the other
  assumptions in the same way.
- **The breakup model is stretched.** A 20-tonne station is far larger than the satellites it was
  calibrated on, and it says nothing about where on the station each piece came from.
- **It has not been compared with a real breakup.** The tests check the numerics and the
  conservation laws, not the prediction.
- **Left out:** the difference in air density between day and night, solar radiation pressure,
  tumbling, and collisions between fragments. Each day's activity is treated as one value, so its
  timing is uncertain by about half a day. Shifting it by that much left two test runs unchanged.
- **The strike is invented:** its time, its place and the interceptor. The station's mass and circular
  orbit are rounded from the real ones, 19,824 kg and 356 x 359 km.

## Checks

For three fragments with different drag, the integrator agrees with a separately written force model
in SciPy to within 5 m over six hours. Without drag it conserves energy to one part in a billion over
30 days. Over the first day, when the steepest reentries happen, 60 s and 5 s steps give every one of
the 8,577 fragments the same fate, and the full 180 days give the same result with the longer steps
used for the 40 runs. The tests also cover conservation of mass and momentum, the size distribution,
and the published result.

## Sources

- Johnson et al., *NASA's new breakup model of EVOLVE 4.0*, Advances in Space Research 28(9), 2001.
- Liou, [Orbital Debris Modeling](https://ntrs.nasa.gov/api/citations/20120003286/downloads/20120003286.pdf),
  NASA, 2012, for the 40 J/g threshold.
- [LUCA2](https://conference.sdo.esoc.esa.int/proceedings/sdc7/paper/354/SDC7-paper354.pdf), ESA Space
  Debris Conference, 2017, for the 8 to 11 cm range and the area of the smallest fragments.
- Picone et al., [NRLMSISE-00](https://doi.org/10.1029/2002JA009430), 2002, through
  [pymsis](https://swxtrec.github.io/pymsis/).
- Geomagnetic indices: Matzka et al., [GFZ Potsdam](https://doi.org/10.5880/Kp.0001), CC BY 4.0.
  F10.7 solar flux: Dominion Radio Astrophysical Observatory and Natural Resources Canada.
  `breakup/data/space_weather_1985.csv` holds the daily Ap and observed F10.7 columns of
  [GFZ's long-term file](https://kp.gfz.de/fileadmin/files_for_gfz_cms/Kp_ap_Ap_SN_F107_since_1932.txt).
- Earth in the picture above: NASA photograph ISS020-E-024040.

The picture was rendered in Blender. It illustrates the breakup and is not output of this code.

The published results used Python 3.12, NumPy 2.5, SciPy 1.18, Numba 0.68 and pymsis 0.13.

The code is under the MIT licence. The data and photograph keep their own terms.
