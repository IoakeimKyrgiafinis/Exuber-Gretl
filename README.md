# exuber for gretl

Tests, dating and real-time monitoring of bubbles (explosive behaviour) in
time series, for [gretl](https://gretl.sourceforge.net/). This is the gretl
version of the R package [exuber](https://github.com/kvasilopoulos/exuber)
by Kostas Vasilopoulos, Efthymios Pavlidis, Enrique Martínez-García and
Simon Spavound.

It covers the recursive right-tailed ADF tests (SADF, GSADF, BSADF) with
Monte Carlo, bootstrap and ready-made critical values, the panel test,
volatility-robust and alternative tests, several dating methods, real-time
monitoring, tests for pairs of series and simulators of bubble processes.
The full description is in the help, [exuber.pdf](exuber.pdf).

## Install

Download `exuber.zip` from the
[Releases](../../releases) page. In gretl choose
**File > Function packages > Install local package** and select it.

The menu entry is **Variable > Unit root tests > Bubble tests (exuber)**,
for time series and for panels. Needs gretl 2023c or later. Tested on
gretl 2023c and 2026b.

## Quick start

```
include exuber.gfn
open djclose.gdt
dataset compact 12 average
smpl djclose --no-missing
bundle b = exuber(djclose, _(min_length = 3, seed = 1))
exuber_plot(b)
```

This tests the Dow Jones index (monthly averages, 1980 to 1989) and dates
its explosive periods. The main one runs from February 1986 to October
1987, the month of the crash.

## Examples

The three plots below come from the Dow Jones example and are also in the
help.

**Testing and dating bubbles** with `exuber()`. Top: the index with its
explosive periods shaded. Bottom: the test statistic against its 95%
critical value. A bubble is dated where the statistic is above it.

![Bubble test for the Dow Jones index](doc/images/test.png)

**Dating a single bubble** with `exuber_dates(djclose, _(method = "hls"))`:
the start, the peak and the recovery.

![Bubble dates for the Dow Jones index](doc/images/dates.png)

**Real-time monitoring** with `exuber_monitor(djclose, _(train = 0.4))`:
after a training sample, each new month is checked as it arrives. The
alarm sounds in February 1986.

![Real-time monitoring of the Dow Jones index](doc/images/monitor.png)

## Build from source

The code is in `src/`, in seven parts. To build `exuber.zip`, open a
terminal in this folder and run

```
gretlcli -b build.inp
```

or open `build.inp` in gretl, set the working directory to this folder
(File > Working directory) and run it. The help is written in LaTeX in
`doc/exuber.tex`. After compiling it, copy `doc/exuber.pdf` to this folder
before building, since the package takes the help from here.

| Folder or file | Contents |
|---|---|
| `src/` | the hansl code |
| `exuber.spec` | the package description used by `build.inp` |
| `exuber_sample.inp` | the sample script shown in gretl |
| `exuber.pdf`, `doc/` | the help and its LaTeX source |
| `examples/` | the stock-index example in gretl, R and Python, the first example of the R package's website with its data, and every group of methods on simulated series |
| `critical_values.mat`, `critical_values/` | the ready-made critical values (`crit = "table"`) and the program that made them |
| `validation/` | the checks described below |

## Checks

- `validation/stress_test.inp`: 218 checks of options, unusual data and
  error messages. All pass on gretl 2023c and 2026b.
- `validation/compare_*.inp`: comparisons with the R package, using the
  stored results in `validation/reference/` and
  `validation/random_series/`, which the `.R` files write.
- `validation/random_calls.py`: calls with random data and options.
  Each must give a result or a message that says what is wrong.

Before running a comparison in gretl, set the working directory to the
`validation` folder.

## Version of the R package

The port follows the development version 2.0.0.9000 of exuber at commit
[`8044973`](https://github.com/kvasilopoulos/exuber/commit/8044973ab25b1bb82092607877030560b8968de3)
of 23 December 2026. That version keeps changing, so later commits may give
other results. Version 2.0.0 on CRAN differs in three places, listed in the
help under "Version compared".

## Problems and suggestions

Please open an [issue](../../issues), or send a pull request.

## Authors and licence

R package exuber by Kostas Vasilopoulos, Efthymios Pavlidis, Enrique Martínez-García and Simon Spavound.

If you use the package, please cite their paper: Vasilopoulos, K., Pavlidis, E. and Martínez-García, E. (2022). exuber: Recursive right-tailed unit root testing with R. *Journal of Statistical Software*, 103(10), 1–26. doi:10.18637/jss.v103.i10

gretl version: Ioakeim Kyrgiafinis and Theodore Panagiotidis (makiskirgiafinis@gmail.com).

Released under the GNU General Public License, version 3 or later, as is the R package. See [LICENSE.md](https://github.com/IoakeimKyrgiafinis/Exuber-Gretl/blob/main/LICENSE.md).
