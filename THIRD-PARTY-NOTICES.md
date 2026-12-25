# Third-party notices

The plugin (`BoofCV_SWT.jar`, package `boofcvswt`) is licensed under the Eclipse Public License 2.0
(see `LICENSE`). It contains no third-party code.

The plugin jar also contains BoofCV and the libraries it needs, unmodified classes from Maven
Central under their own licenses. Their packages are renamed (prefix `boofcvswt.lib.`), so that
other jars in `plugins/jars` (e.g. another version of BoofCV or EJML) cannot replace them. The
license text is in the folder `licenses` (in the jar: `META-INF/licenses`).
None of the libraries is under the GPL or LGPL: trove4j (LGPL-2.1), a dependency of BoofCV, is
left out, the parts of BoofCV used by the plugin do not need it (the lens calibration uses its own
adjustment instead of the bundle adjustment of BoofCV, which needs trove4j).

| Library | Version | License | License text |
|---|---|---|---|
| BoofCV: boofcv-feature, boofcv-geo, boofcv-ip, boofcv-recognition, boofcv-types (Peter Abeles) | 1.2.4 | Apache-2.0 | `licenses/Apache-2.0.txt` |
| DDogleg (Peter Abeles) | 0.24.1 | Apache-2.0 | `licenses/Apache-2.0.txt` |
| EJML: core, ddense, fdense, cdense, zdense, dsparse, fsparse, simple (Peter Abeles), with the concurrency classes `pabeles.concurrency` in ejml-core | 0.44.0 | Apache-2.0 | `licenses/Apache-2.0.txt` |
| GeoRegression (Peter Abeles) | 0.28.1 | Apache-2.0 | `licenses/Apache-2.0.txt` |

Sources: https://github.com/lessthanoptimal/BoofCV, https://github.com/lessthanoptimal/ddogleg,
https://github.com/lessthanoptimal/ejml, https://github.com/lessthanoptimal/GeoRegression
