# calculate_features.R --------------------------------------------------------
# Bout-level feature calculation for a tidy sensor tsibble
# (key = c(id, bout), index = sample_in_bout or datetime, one column per stream).
# Modelled on theft::calculate_features(), but multivariate: any sensor columns
# can be chosen, and features that combine axes (ODBA, VeDBA, pitch, cor_x_y)
# are supported.
#
# Requires: tsibble, tibble, dplyr, tidyr, tidyselect, rlang, vctrs, zoo,
#           entropy, Rcatch22
#
# Named calc_features(), not calculate_features(), so it can be loaded
# alongside {theft} without masking theft::calculate_features().
#
# =============================================================================
# HOW FEATURES ARE ORGANISED: a library, with sets as membership lists
# =============================================================================
# Every distinct feature is computed ONCE, under one canonical column name:
#
#     <family>__<stream>__<feature>
#
#   family   how it is computed: stat, seq, pair, dba, orient, freq, catch22, custom
#   stream   the column(s) it is computed from, joined with "_" for features
#            that use several (e.g. acc_x_acc_y_acc_z); always DEVICE names
#   feature  the feature itself (mean, sd, ODBA, pitch_mean, ...)
#
#   e.g. stat__acc_z__sd, pair__acc_x_acc_y__cor, dba__acc_x_acc_y_acc_z__ODBA,
#        orient__acc_x_acc_y_acc_z__pitch_mean, catch22__acc_x__DN_HistogramMode_5
#
# A published feature set is a LIST of library features. Requesting several
# sets returns their union with no duplicated columns: collins and
# harvey_carroll share 9 features, rabc_time2 contains all of rabc_time1, and
# so on. Which set(s) each column belongs to is recorded in a lookup table,
# returned as the "feature_info" attribute of the output (one row per column x
# set) and read with feature_info(x). project_features() and
# explore_features() use it, so `feature_set = "collins"` still works there.
# feature_sets() lists every set and what it contains.
#
# =============================================================================
# SENSORS AND AXIS ROLES (`sensors` argument)
# =============================================================================
# A small table, one row per sensor column, passed explicitly on each call:
#
#   sensor  type           column  role   sign
#   acc     accelerometer  acc_x   sway      1
#   acc     accelerometer  acc_y   surge     1
#   acc     accelerometer  acc_z   heave     1
#
#   sensor  groups columns into one physical sensor (free text)
#   type    "accelerometer" is recognised by the accelerometer sets (DBA, pitch,
#           roll ...). Anything else ("gyroscope", "temperature") is allowed and
#           is used only by the generic sets (catch22, stats) and custom features.
#   role    optional, free text: name the body axis however suits the sensor
#           (surge/sway/heave for accelerometers, roll/pitch/yaw for gyros...).
#           The published accelerometer sets that are defined on body axes look
#           for roles named exactly "surge", "sway" and "heave".
#   sign    optional, 1 (default) or -1. -1 means the device axis points the
#           opposite way to the role's positive direction (surge: towards the
#           head; heave: towards the back). Signs are applied to that column
#           BEFORE any feature is computed, so every feature of that column uses
#           the corrected values; a message lists flipped columns.
#
# `sensors = NULL` (default): columns named acc_x / acc_y / acc_z among `cols`
#   are treated as one accelerometer with no roles -- the previous behaviour.
#
# One mapping per call. Roles that change by individual, attachment or over
# time (tag slippage) are not handled here: calc_features() never re-orients
# data. That is the job of separate, explicit steps on the per-sample tsibble
# (planned: check_orientation() / reorient()), after which one mapping holds.
#
# =============================================================================
# FEATURE SETS (see feature_sets() for the exact contents)
# =============================================================================
# Generic, any sensor:
#   catch22        Rcatch22 on every selected stream; catch24 = TRUE adds
#                  DN_Mean, DN_Spread_Std.
#   stats          every stat-family feature (below) on every selected stream.
#   eikelboom      Eikelboom et al. 2026 IMU features, on every selected stream
#                  (acc, gyro, magnetometer ...): summary -- min, q25, q50, q75,
#                  max, mean, sd, skew, kurtosis; sequential -- acf1, diff_acf1,
#                  diff_sd, mean_crossings, arv; frequency -- fft_amp1..5,
#                  fft_freq1..5, fft_energy, fft_entropy. 26 per stream (78 on a
#                  tri-axial accelerometer). Needs `fs`.
#   wavelet        Sakamoto et al. 2009, as implemented in BEBE (Hoffman et
#                  al. 2024): continuous wavelet transform (complex Morlet)
#                  of every selected stream at 15 periods spaced
#                  logarithmically from 2 / fs (the shortest period the
#                  sampling rate can show) to `wavelet_cmax_s`; feature =
#                  mean amplitude over the bout at each period (cwt_p01 =
#                  shortest ... cwt_p15 = longest). Sakamoto's "behaviour
#                  spectrum". 15 per stream (45 on a tri-axial tag). Needs fs.
#
# Accelerometer, device axes (no roles needed):
#   rabc_time1     rabc time domain: per-axis mean, variance, sd, max, min,
#                  range; ODBA. Exact parity with rabc.
#   rabc_time2     rabc_time1 + per-axis norm; per-pair cov, cor, meandiff,
#                  sddiff; per-axis varsba, vardba, maxdba. Exact parity.
#   rabc_freq      per-axis freqmain, freqamp, entropy. Exact parity.
#   yu_full        Yu et al. 2021 Table 1, 78 features on a tri-axial tag:
#                  per-axis mean, variance, sd, cv, skew, kurtosis, max, min,
#                  range, norm, absdiff_mean, diff_var, q25, q50, q75; per-pair
#                  cov, cor, meandiff, sddiff; per-axis varsba, vardba, meandba,
#                  maxdba; ODBA; pitch_mean, roll_mean; per-axis freqmain,
#                  freqamp. Pitch and roll need roles: without them they are
#                  skipped (with a message), leaving 76.
#   arrieta        Arrieta 2025 Table 3.1: per-axis kurtosis, skew, static
#                  acceleration (= mean), dynamic acceleration (= meandba);
#                  ODBA; VeDBA. 14 on a tri-axial tag.
#   vaadia         Vaadia et al. 2025 (griffon vultures; code: github.com/
#                  Orrslab/ACC_behavior_classification): per-axis mean, max,
#                  min, range, sd, skew, kurtosis, norm, q25, q50, q75,
#                  mean_amplitude; per-pair cov, cor, meandiff, sddiff.
#                  48 on a tri-axial tag.
#   nathan         Nathan et al. 2012 (griffon vultures), the "Nathan" set of
#                  BEBE (Hoffman et al. 2024): per axis AND for q (vector
#                  magnitude sqrt(x^2 + y^2 + z^2)) mean, sd, skew, kurtosis,
#                  max, min, acf1, trend; per-pair cor; ODBA; circular
#                  variance of inclination acos(z / q) and of azimuth
#                  atan2(y, x). 38 on a tri-axial tag (device axes, in the
#                  order given in `cols`: x, y, z).
#
# Accelerometer, body axes (roles surge/sway/heave REQUIRED; error if missing):
#   yu_reduced     Yu et al. 2021 simplified set (backpacks, collars, legs):
#                  mean and sd of surge and heave; ODBA. 5 features.
#   yu_reduced_ear Yu et al. 2021 ear-tag variant: mean and sd of heave, heave
#                  freqmain; ODBA. 4 features.
#   collins        Collins et al. 2015: mean and sd of surge, sway, heave;
#                  pitch_mean, roll_mean; ODBA; VeDBA. 10 features.
#   harvey_carroll Harvey-Carroll et al. 2024: mean, sd, min, max of surge,
#                  sway, heave; pitch_mean, pitch_sd, roll_mean, roll_sd; ODBA;
#                  VeDBA. 18 features. Strict superset of collins.
#   webb           Webb, Ryan & Thomas 2026 (platypus), Table 2: ODBA_rel,
#                  vecmag_mean, ODBA; verthoriz_mean, verthoriz_sd,
#                  roll_mean; mean and sd of surge, sway, heave; cv of sway;
#                  spectral entropy (fft_entropy) of sway and surge; spectral
#                  centroid of surge; dominant frequency (fft_freq1) of
#                  surge, sway, heave. 19 features; needs fs. Several
#                  definitions are ours (see "HOW EACH PAPER DIFFERS").
#
# With fewer than three accelerometer axes selected, nothing errors: ODBA /
# VeDBA become PDBA_<axes> / PVeDBA_<axes> (e.g. PDBA_xz) and pair features are
# limited to the axes present. Sets needing a role that is not selected error.
#
# =============================================================================
# FEATURE DEFINITIONS (harmonised: one definition per feature, per bout)
# =============================================================================
#   stat   mean, variance (n-1), sd (n-1), cv = sd / mean, skew = m3 / m2^1.5,
#          kurtosis = m4 / m2^2 - 3 (excess), max, min, range, norm =
#          sqrt(sum(a^2)), absdiff_mean = mean(|diff(a)|), diff_var =
#          var(diff(a)), q25 / q50 / q75 (quantile type 7).
#   seq    acf1 = lag-1 autocorrelation (as stats::acf / tsfeatures x_acf1),
#          diff_acf1 = acf1 of diff(a) (tsfeatures diff1_acf1), diff_sd =
#          sd(diff(a)), mean_crossings = number of times a crosses its own
#          mean (sign changes of a - mean(a)), arv = average rectified value
#          mean(|a|), mean_amplitude = mean |difference| between consecutive
#          local extrema (peak-to-trough height), exactly as Vaadia et al.'s
#          mean_amplitude(): turning points are where sign(diff(a)) flips
#          from +1 to -1 or back. trend = slope of a least-squares line
#          through the bout against sample number (units per sample;
#          Nathan et al.'s "coefficient for a linear regression").
#   vec    on the vector magnitude q = sqrt(x^2 + y^2 + z^2), per sample:
#          q_mean, q_sd, q_skew, q_kurtosis, q_max, q_min, q_acf1, q_trend
#          (definitions as stat / seq). incl_circvar, azim_circvar = circular
#          variance 1 - |mean(exp(i theta))| of inclination theta =
#          acos(z / q) and azimuth theta = atan2(y, x) (Nathan et al. 2012;
#          they write tan^-1(y / x); atan2 keeps the full circle). x, y, z =
#          the accelerometer's axes in the order given in `cols`; with fewer
#          than three axes the angles are NA.
#   wavelet scipy.signal.morlet2 wavelet (as BEBE): psi(t) = pi^-1/4 s^-1/2
#          exp(i w0 t / s) exp(-(t / s)^2 / 2), length 10 s samples, width
#          s = w0 * fs * period / (2 pi); convolved with the bout
#          ("same"), amplitude |W| averaged over the bout's samples.
#          Periods: P_k = (2 / fs) * (wavelet_cmax_s * fs / 2)^(k / 14),
#          k = 0..14. Unlike BEBE, each bout is transformed on its own (they
#          transform the continuous record), so the bout is padded by mirror
#          reflection to stop its ends acting as steps; long periods in a
#          short bout are therefore partly estimated from mirrored data.
#          BEBE also z-scores each channel over the whole dataset first; that
#          only rescales each feature by a constant, which the normalisation
#          before clustering removes, so it is not done here.
#   pair   cov, cor (Pearson), meandiff = mean(a - b), sddiff = sd(a - b),
#          in the order xy, yz, xz.
#   dba    static acceleration s = centred rolling mean over `winlen_dba`;
#          dynamic d = a - s. Per axis: varsba = var(s), vardba = var(|d|),
#          meandba = mean(|d|), maxdba = max(|d|). Vector: ODBA = mean of
#          sum(|d|) over axes; VeDBA = mean of sqrt(sum(d^2)). Edge samples
#          (NA static) are excluded. Also on the vector: vecmag_mean = mean
#          of sqrt(sum(a^2)) (raw acceleration, all samples: ~1 g at rest);
#          ODBA_rel = ODBA / vecmag_mean (share of the total acceleration
#          that is dynamic; unitless).
#   orient per sample, in degrees: pitch = atan(surge / sqrt(sway^2 + heave^2)),
#          roll = atan(sway / sqrt(surge^2 + heave^2)) (Collins 2015 eqs);
#          then pitch_mean, pitch_sd, roll_mean, roll_sd over the bout.
#          Vertical vs horizontal (raw acceleration, horizontal plane =
#          surge and sway): verthoriz_mean = mean(heave) /
#          mean(sqrt(surge^2 + sway^2)) (signed: sign of heave kept);
#          verthoriz_sd = sd(heave) / sqrt(var(surge) + var(sway)).
#   freq   detrended FFT: freqmain = bin * fs / n (rabc convention: one bin
#          high, i.e. 0.2 Hz high for 100 samples at 20 Hz), freqamp = amplitude
#          of that bin, entropy = spectral entropy^2 / (n / 2).
#          fft_* (eikelboom): FFT of a - mean(a), one-sided, DC excluded.
#          fft_amp1..5 = the five largest single-sided amplitudes (2|X_k|/n,
#          in the signal's units; |X_k|/n at Nyquist), descending; fft_freq1..5
#          = their frequencies k * fs / n (true bin frequency, NOT the rabc
#          convention); fft_energy = sum over non-DC bins of |X_k|^2 / n^2
#          (Bao & Intille 2004); fft_entropy = Shannon entropy of the normalised
#          one-sided power spectrum, divided by log(number of bins), so 0-1.
#          spec_centroid = amplitude-weighted mean frequency of the same
#          one-sided spectrum (DC excluded, true bin frequencies k * fs / n):
#          sum(f_k |X_k|) / sum(|X_k|), in Hz (as seewave::specprop's
#          centroid and librosa's spectral_centroid).
#
# =============================================================================
# HOW EACH PAPER DIFFERS FROM THESE DEFINITIONS, AND HOW TO MATCH IT
# =============================================================================
# Yu et al. 2021 (yu_full, yu_reduced, yu_reduced_ear)
#   * Computed per bout on device axes, as here.
#   * "Mean difference of continuous points" is ambiguous: read literally,
#     mean(diff(a)) = (last - first) / (n - 1), which carries almost no
#     information. We use mean(|diff(a)|). For the literal version:
#     features = list(diff_mean = \(v) mean(diff(v))).
#   * Pitch / roll: Yu derives them from the bout means of the axes (Table 2
#     lists "mean" as their dependency); we average per-sample angles
#     (Collins). Nearly identical unless the bout is very dynamic. To match:
#     cross_feature(c("acc_y", "acc_x", "acc_z"),
#       \(s, w, h) atan(mean(s) / sqrt(mean(w)^2 + mean(h)^2)) * 180 / pi)
#   * Skew / kurtosis estimator unspecified (R default via e1071 is type 3).
#     For another type: features = list(kurt3 = \(v) e1071::kurtosis(v, type = 3)).
#   * DBA smoothing window is not reported; set winlen_dba(_s) to the value used.
#
# Collins et al. 2015 (collins)
#   * Metrics computed over 1 s MOVING windows, not per bout. Here each bout is
#     summarised once; for 1 s bouts the two coincide: make_bouts(duration_s = 1).
#   * Static acceleration smoothed over 1 s: winlen_dba_s = 1.
#
# Harvey-Carroll et al. 2024 (harvey_carroll)
#   * Per window (5 s at 50 Hz best for discrete behaviours, 7 s at 10 Hz for
#     activity levels): make_bouts(duration_s = 5).
#   * Static-acceleration window not stated in the main text (Additional file 2);
#     set winlen_dba(_s) accordingly.
#
# Arrieta 2025 (arrieta)
#   * Features on 5 s RIGHT-aligned rolling windows at every sample, fed in
#     alongside the raw signal after resampling to 10 or 25 Hz. Here: per bout.
#   * Static acceleration = mean over the whole 5 s window, and dynamic = raw
#     minus that mean. Our meandba uses a centred smoothing window instead; to
#     match Arrieta, use 5 s bouts and winlen_dba = the bout length in samples
#     (static then = bout mean, with edge NAs; or write it directly:
#     features = list(dyn = \(v) mean(abs(v - mean(v))))).
#   * Table 3.1 formula typos (ODBA's third term |az - ay|, VeDBA without mean
#     subtraction, malformed skew denominator): standard definitions used.
#   * Kurtosis/skew use the bias-adjusted (k2-based) estimators; we use the
#     moment estimators above (differences are negligible at n >= 50).
#
# Eikelboom et al. 2026 (eikelboom)
#   * The paper lists the features but not their formulas; definitions follow
#     the sources it cites: Hyndman et al. 2020 (tsfeatures) for acf1 /
#     diff_acf1, Bao & Intille 2004 for spectral energy and entropy.
#   * Computed per input variable: 3 per feature for tri-axial data, 1 for the
#     "dimension-reduced" (magnitude) input, 21 for the "blown-up" input. To
#     reproduce the magnitude version, add a column first, e.g.
#     mutate(acc_mag = sqrt(acc_x^2 + acc_y^2 + acc_z^2)), and select it.
#   * fft_energy excluding DC equals the population variance of the bout
#     exactly (Parseval), so it is redundant with variance / sd. If their
#     implementation kept the DC term, the equivalent is mean(a^2):
#     features = list(energy_dc = \(v) mean(v^2)).
#   * "Average rectified value" read as mean(|a|), the standard definition;
#     on raw acceleration this mostly reflects posture (gravity). For the
#     dynamic version: features = list(arv_dyn = \(v) mean(abs(v - mean(v)))).
#   * Entropy normalised to 0-1 (divided by log of the number of bins) so it
#     is comparable across bout lengths; un-normalised = fft_entropy * log(K).
#
# Vaadia et al. 2025 (vaadia)
#   * Source of truth is their code (1 - building_rf_model.Rmd, section 6),
#     which computes 48 features. The paper's text says 47, and its feature
#     table lists 15 feature types (45 features) without the per-pair
#     correlations; the code computes cor and the random forest uses it, so
#     cor is included.
#   * Bouts: 5 s at 20 Hz (100 samples); incomplete bouts dropped. Their ACC is
#     calibrated per tag (slope and intercept from a six-orientation
#     calibration) before features are computed; the published training data
#     are already calibrated.
#   * Kurtosis: moments::kurtosis() is Pearson's (non-excess) m4 / m2^2; ours
#     is excess, so Vaadia's value = ours + 3. Rankings, tree splits and every
#     screen_features() criterion are unaffected. To match the values exactly:
#     features = list(kurt_pearson = \(v) { d <- v - mean(v); mean(d^4) / mean(d^2)^2 }).
#     moments::skewness() = m3 / m2^1.5, identical to ours.
#   * mean_amplitude is reproduced exactly, including two quirks of the
#     original: a peak or trough with a flat top (the same value repeated at
#     the turning point) is not detected, and a bout with fewer than two
#     turning points (a perfectly smooth or flat signal) gives NA (NaN in
#     their code).
#
# rabc (rabc_time1, rabc_time2, rabc_freq): exact parity with the original
#   functions, checked numerically (rolling mean, ODBA, freq conventions).
#
# =============================================================================
# OUTPUT, MISSING VALUES, CUSTOM FEATURES
# =============================================================================
# A plain tibble, one row per bout: key columns (e.g. id, bout), then context
# columns (any non-selected column constant within every bout, e.g.
# attachment, label), then feature columns, in the order of the requested sets
# (each feature at its first appearance), then custom features. Attribute
# "feature_info" holds the set membership; read it with feature_info(x).
# feature_long() pivots to a long theft-style layout.
#
# Missing values: a feature is NA for a bout if any column it uses has an NA /
# non-finite value in that bout (per stream for single-stream features; any of
# the axes for ODBA, VeDBA, pitch, roll, pair features), or if it is undefined
# (cor of a constant signal, cv with mean 0). One message per family reports
# how many bouts are affected.
#
# Custom features (`features`, as in theft::calculate_features())
#   * a plain function -> applied to every selected stream separately:
#     list(mean = mean, sd = sd) -> custom__<stream>__mean, ...
#   * cross_feature(cols, fn, window = FALSE) -> one feature from several
#     streams; arguments are POSITIONAL, matched to `cols` in the order given.
#     window = TRUE appends the resolved smoothing window (samples) as one more
#     argument. roll_static(v, winlen) is the exact static-acceleration filter
#     the dba family uses. Column: custom__<col1>_<col2>..__<name>.
#   Every function must return one number; one that errors or returns
#   something else yields NA for that bout.
#
# Nathan et al. 2012 / BEBE (nathan)
#   * Per bout here; BEBE computes the same statistics on a window centred
#     on every sample (window length tuned 0.5-16 s).
#   * ODBA: our dba-family ODBA (static = running mean over `winlen_dba`).
#     BEBE uses a high-pass filter with a tuned cutoff; Nathan et al. a
#     running mean.
#   * kurtosis is excess kurtosis (as scipy, which BEBE used).
#
# Sakamoto et al. 2009 / BEBE (wavelet)
#   * Sakamoto: Morlet w0 = 10, 64 periods 0.05-1 s, amplitude averaged per
#     second, then k-means. BEBE: 15 periods, w0 in {5, 10, 20}, longest
#     period in {1, 10, 100, 1000} s, tuned. Defaults here: w0 = 10, longest
#     period 1 s (Sakamoto), 15 periods (BEBE). Change with `wavelet_w0`,
#     `wavelet_cmax_s`; keep the longest period well under the bout length.
#
# Webb, Ryan & Thomas 2026 (webb; bioRxiv 10.64898/2026.08.05.743151)
#   * Table 2 names the features; the formulas are in their Supplement
#     S1-S3, which we have not seen. Our choices:
#     - ODBA_rel ("normalised ODBA"): ODBA / vecmag_mean. They may instead
#       normalise by each individual (e.g. ODBA / that animal's mean ODBA),
#       which is not a per-bout feature.
#     - Mean_vecMag: mean raw vector magnitude (vecmag_mean), not VeDBA.
#     - VertHoriz_Mean / _SD: verthoriz_mean, verthoriz_sd as defined above.
#     - Mean_X/Y/Z, SD_X/Y/Z, CV_Y: on raw acceleration (stat family). Their
#       text mentions mean and SD of DYNAMIC acceleration for the summary
#       model; but "mean heave reflecting buoyancy" needs the static part, so
#       we use raw. Dynamic versions: meandba / vardba in the dba family.
#     - specEnt: fft_entropy (normalised 0-1); domF: fft_freq1 (frequency of
#       the largest non-DC bin, true bin frequency); specCent: spec_centroid.
#   * Their axes: X = surge, Y = sway, Z = heave, so the set needs roles.
#
# Dynamic-acceleration window (any dba-family feature, or cross_feature(window = TRUE)):
#   winlen_dba_s (seconds, needs fs; rounded to an odd number of samples:
#   2 * floor(winlen_dba_s * fs / 2) + 1) OR winlen_dba (samples). No default.
#
# `seed`: every feature implemented so far is deterministic. The argument
#   exists for parity with theft::calculate_features() and future sets.

# =============================================================================
# Feature registry
# =============================================================================

.stat_features <- c(
    "mean",
    "variance",
    "sd",
    "cv",
    "skew",
    "kurtosis",
    "max",
    "min",
    "range",
    "norm",
    "absdiff_mean",
    "diff_var",
    "q25",
    "q50",
    "q75"
)
.pair_features <- c("cov", "cor", "meandiff", "sddiff")
.vec_features <- c(
    "q_mean",
    "q_sd",
    "q_skew",
    "q_kurtosis",
    "q_max",
    "q_min",
    "q_acf1",
    "q_trend",
    "incl_circvar",
    "azim_circvar"
)
.wavelet_features <- sprintf("cwt_p%02d", 1:15)
.seq_features <- c("acf1", "diff_acf1", "diff_sd", "mean_crossings", "arv")
.fft_features <- c(
    paste0("fft_amp", 1:5),
    paste0("fft_freq", 1:5),
    "fft_energy",
    "fft_entropy"
)
.body_roles <- c("surge", "sway", "heave")

.reg <- function(set, family, feature, target) {
    tibble::tibble(
        feature_set = set,
        family = family,
        feature = feature,
        target = target
    )
}

# One row per (set, feature, target), in each set's documented order.
# target: "stream"  every selected stream
#         "axis"    every selected axis of each accelerometer
#         "pair"    every pair of selected axes of each accelerometer
#         "vector"  each accelerometer as a whole (ODBA, VeDBA)
#         "role:<r>" the axis with role <r>
#         "roles"   the surge, sway and heave axes together (pitch, roll)
.feature_registry <- function() {
    rabc1 <- list(
        .reg(
            "rabc_time1",
            "stat",
            c("mean", "variance", "sd", "max", "min", "range"),
            "axis"
        ),
        .reg("rabc_time1", "dba", "ODBA", "vector")
    )
    rabc2 <- c(
        lapply(rabc1, function(r) {
            r$feature_set <- "rabc_time2"
            r
        }),
        list(
            .reg("rabc_time2", "stat", "norm", "axis"),
            .reg("rabc_time2", "pair", .pair_features, "pair"),
            .reg("rabc_time2", "dba", c("varsba", "vardba", "maxdba"), "axis")
        )
    )
    role_stats <- function(set, roles, feats) {
        lapply(feats, function(f) {
            dplyr::bind_rows(lapply(roles, function(r) {
                .reg(set, "stat", f, paste0("role:", r))
            }))
        })
    }

    dplyr::bind_rows(
        .reg("catch22", "catch22", "catch22", "stream"),
        .reg("stats", "stat", .stat_features, "stream"),
        rabc1,
        rabc2,
        .reg("rabc_freq", "freq", c("freqmain", "freqamp", "entropy"), "axis"),
        # Yu et al. 2021, Table 1 order
        .reg(
            "yu_full",
            "stat",
            c(
                "mean",
                "variance",
                "sd",
                "cv",
                "skew",
                "kurtosis",
                "max",
                "min",
                "range",
                "norm"
            ),
            "axis"
        ),
        .reg("yu_full", "pair", .pair_features, "pair"),
        .reg(
            "yu_full",
            "dba",
            c("varsba", "vardba", "meandba", "maxdba"),
            "axis"
        ),
        .reg("yu_full", "dba", "ODBA", "vector"),
        .reg("yu_full", "orient", c("pitch_mean", "roll_mean"), "roles"),
        .reg("yu_full", "stat", c("absdiff_mean", "diff_var"), "axis"),
        .reg("yu_full", "freq", c("freqmain", "freqamp"), "axis"),
        .reg("yu_full", "stat", c("q25", "q50", "q75"), "axis"),
        # Yu et al. 2021 simplified sets
        role_stats("yu_reduced", c("surge", "heave"), c("mean", "sd")),
        .reg("yu_reduced", "dba", "ODBA", "vector"),
        role_stats("yu_reduced_ear", "heave", c("mean", "sd")),
        .reg("yu_reduced_ear", "dba", "ODBA", "vector"),
        .reg("yu_reduced_ear", "freq", "freqmain", "role:heave"),
        # Collins et al. 2015
        role_stats("collins", .body_roles, c("mean", "sd")),
        .reg("collins", "orient", c("pitch_mean", "roll_mean"), "roles"),
        .reg("collins", "dba", c("ODBA", "VeDBA"), "vector"),
        # Harvey-Carroll et al. 2024
        .reg("harvey_carroll", "dba", c("ODBA", "VeDBA"), "vector"),
        role_stats(
            "harvey_carroll",
            .body_roles,
            c("mean", "sd", "min", "max")
        ),
        .reg(
            "harvey_carroll",
            "orient",
            c("pitch_mean", "pitch_sd", "roll_mean", "roll_sd"),
            "roles"
        ),
        # Arrieta 2025, Table 3.1
        .reg("arrieta", "stat", c("kurtosis", "skew", "mean"), "axis"),
        .reg("arrieta", "dba", "meandba", "axis"),
        .reg("arrieta", "dba", c("ODBA", "VeDBA"), "vector"),
        # Eikelboom et al. 2026: summary, sequential, frequency-domain, per stream
        .reg(
            "eikelboom",
            "stat",
            c(
                "min",
                "q25",
                "q50",
                "q75",
                "max",
                "mean",
                "sd",
                "skew",
                "kurtosis"
            ),
            "stream"
        ),
        .reg("eikelboom", "seq", .seq_features, "stream"),
        .reg("eikelboom", "freq", .fft_features, "stream"),
        # Vaadia et al. 2025, order of their code (section 6)
        .reg(
            "vaadia",
            "stat",
            c(
                "mean",
                "range",
                "sd",
                "skew",
                "kurtosis",
                "max",
                "min",
                "norm",
                "q25",
                "q50",
                "q75"
            ),
            "axis"
        ),
        .reg("vaadia", "pair", .pair_features, "pair"),
        .reg("vaadia", "seq", "mean_amplitude", "axis"),
        # Nathan et al. 2012, as the BEBE "Nathan" set (device axes)
        .reg(
            "nathan",
            "stat",
            c("mean", "sd", "skew", "kurtosis", "max", "min"),
            "axis"
        ),
        .reg("nathan", "seq", c("acf1", "trend"), "axis"),
        .reg("nathan", "vec", .vec_features, "vector"),
        .reg("nathan", "pair", "cor", "pair"),
        .reg("nathan", "dba", "ODBA", "vector"),
        # Sakamoto et al. 2009 via BEBE: wavelet amplitude at 15 periods
        .reg("wavelet", "wavelet", .wavelet_features, "stream"),
        # Webb, Ryan & Thomas 2026, Table 2 order (X = surge, Y = sway, Z = heave)
        .reg("webb", "dba", c("ODBA_rel", "vecmag_mean", "ODBA"), "vector"),
        .reg("webb", "orient", c("verthoriz_mean", "verthoriz_sd", "roll_mean"), "roles"),
        role_stats("webb", c("heave", "sway", "surge"), "mean"),
        role_stats("webb", c("heave", "sway", "surge"), "sd"),
        .reg("webb", "stat", "cv", "role:sway"),
        .reg("webb", "freq", "fft_entropy", "role:sway"),
        .reg("webb", "freq", "fft_entropy", "role:surge"),
        .reg("webb", "freq", "spec_centroid", "role:surge"),
        .reg("webb", "freq", "fft_freq1", "role:heave"),
        .reg("webb", "freq", "fft_freq1", "role:sway"),
        .reg("webb", "freq", "fft_freq1", "role:surge")
    )
}

.set_info <- tibble::tribble(
    ~feature_set     , ~needs                                   , ~source                                                 ,
    "catch22"        , "any sensor"                             , "Lubba et al. 2019 (Rcatch22)"                          ,
    "stats"          , "any sensor"                             , "generic per-stream summaries"                          ,
    "rabc_time1"     , "accelerometer"                          , "rabc (Yu & Klaassen); exact parity"                    ,
    "rabc_time2"     , "accelerometer"                          , "rabc expanded; exact parity"                           ,
    "rabc_freq"      , "accelerometer"                          , "rabc; exact parity"                                    ,
    "yu_full"        , "accelerometer (+ roles for pitch/roll)" , "Yu et al. 2021, Table 1"                               ,
    "yu_reduced"     , "accelerometer + roles"                  , "Yu et al. 2021, simplified (backpack/collar/leg)"      ,
    "yu_reduced_ear" , "accelerometer + roles"                  , "Yu et al. 2021, simplified (ear tag)"                  ,
    "collins"        , "accelerometer + roles"                  , "Collins et al. 2015"                                   ,
    "harvey_carroll" , "accelerometer + roles"                  , "Harvey-Carroll et al. 2024"                            ,
    "arrieta"        , "accelerometer"                          , "Arrieta 2025, Table 3.1"                               ,
    "eikelboom"      , "any sensor (needs fs)"                  , "Eikelboom et al. 2026, IMU features"                   ,
    "vaadia"         , "accelerometer"                          , "Vaadia et al. 2025 (griffon vultures), code section 6" ,
    "webb"           , "accelerometer + roles (needs fs)"       , "Webb, Ryan & Thomas 2026 (platypus), Table 2"          ,
    "nathan"         , "accelerometer"                          , "Nathan et al. 2012; the BEBE Nathan set (Hoffman et al. 2024)" ,
    "wavelet"        , "any sensor (needs fs)"                  , "Sakamoto et al. 2009; the BEBE Wavelet set (Hoffman et al. 2024)"
)
.feature_set_names <- .set_info$feature_set
.role_sets <- c("yu_reduced", "yu_reduced_ear", "collins", "harvey_carroll", "webb")

#' List the available feature sets and what each contains
#'
#' @param set Optional character vector of set names to show.
#' @return A tibble, one row per (set, family, feature, applies_to), plus where
#'   the set comes from and what it needs.
#' @examples
#' feature_sets()
#' feature_sets("collins")
#' feature_sets() |> dplyr::count(feature_set)
feature_sets <- function(set = NULL) {
    applies <- c(
        stream = "every selected stream",
        axis = "each accelerometer axis",
        pair = "each pair of accelerometer axes",
        vector = "accelerometer as a whole",
        roles = "surge + sway + heave together"
    )
    reg <- .feature_registry()
    reg$applies_to <- ifelse(
        startsWith(reg$target, "role:"),
        paste0("the ", sub("role:", "", reg$target, fixed = TRUE), " axis"),
        applies[reg$target]
    )
    reg$feature[
        reg$family == "catch22"
    ] <- "22 catch22 features (24 with catch24 = TRUE)"
    out <- dplyr::left_join(
        reg[c("feature_set", "family", "feature", "applies_to")],
        .set_info,
        by = "feature_set"
    )
    if (!is.null(set)) {
        unknown <- setdiff(set, .feature_set_names)
        if (length(unknown)) {
            rlang::abort(paste0(
                "Unknown set(s): ",
                paste(unknown, collapse = ", ")
            ))
        }
        out <- out[out$feature_set %in% set, ]
    }
    out
}

#' Feature-set membership of a calc_features() output
#'
#' @param x Output of calc_features().
#' @return A tibble, one row per (column, feature_set): column, feature_set,
#'   family, stream, feature. NULL (with a message) if the attribute was lost,
#'   e.g. after bind_rows() or a round trip through a file.
feature_info <- function(x) {
    info <- attr(x, "feature_info", exact = TRUE)
    if (is.null(info)) {
        rlang::inform(
            "No feature_info attribute (lost by e.g. bind_rows(), or saved without it)."
        )
        return(NULL)
    }
    info[info$column %in% names(x), ]
}

# =============================================================================
# Main function
# =============================================================================

#' Calculate bout-level features from a sensor tsibble
#'
#' @param data        A tsibble. Every key combination (e.g. id + bout) is one
#'                    bout and yields one row of features.
#' @param cols        Sensor streams to use, as tidyselect: `acc_x`,
#'                    `c(acc_x, acc_y, acc_z)`, `starts_with("acc_")`, ...
#' @param feature_set One or more set names (see feature_sets()). Can be
#'                    `NULL` if `features` is given.
#' @param catch24     Also compute catch24 when catch22 is requested.
#' @param features    Optional named list of custom features: plain functions
#'                    (applied per stream) and/or cross_feature() entries.
#' @param sensors     Optional sensor table (sensor, type, column, role, sign);
#'                    see the file header. NULL treats acc_x/acc_y/acc_z as one
#'                    accelerometer without roles.
#' @param winlen_dba_s Static-acceleration window in SECONDS (needs `fs`).
#' @param winlen_dba  The same window in SAMPLES. Give one of the two whenever a
#'                    dba-family feature or cross_feature(window = TRUE) is used.
#' @param fs          Sampling rate in Hz. Needed for freq and wavelet features
#'                    and for `winlen_dba_s`.
#' @param wavelet_w0  "wavelet" set: Morlet w0, the trade-off between time and
#'                    frequency resolution (Sakamoto 10; BEBE tried 5, 10, 20).
#' @param wavelet_cmax_s "wavelet" set: longest period in seconds (Sakamoto 1).
#'                    The shortest is 2 / fs.
#' @param seed        Integer for set.seed(), or NULL to leave the RNG alone.
#' @param verbose     Print progress messages.
#'
#' @return A tibble with one row per bout and a "feature_info" attribute
#'   (see the file header and feature_info()).
#' @examples
#' vulture_sensors <- tibble::tribble(
#'   ~sensor, ~type,           ~column, ~role,   ~sign,
#'   "acc",   "accelerometer", "acc_x", "sway",  1,
#'   "acc",   "accelerometer", "acc_y", "surge", 1,
#'   "acc",   "accelerometer", "acc_z", "heave", 1
#' )
#' calc_features(vultures_tsbl, c(acc_x, acc_y, acc_z),
#'               feature_set = c("collins", "harvey_carroll", "yu_full"),
#'               sensors = vulture_sensors, winlen_dba_s = 1, fs = 20)
calc_features <- function(
    data,
    cols,
    feature_set = "catch22",
    catch24 = FALSE,
    features = NULL,
    sensors = NULL,
    winlen_dba_s = NULL,
    winlen_dba = NULL,
    fs = NULL,
    wavelet_w0 = 10,
    wavelet_cmax_s = 1,
    seed = 123,
    verbose = TRUE
) {
    say <- function(...) if (verbose) rlang::inform(paste0(...))

    # ---- input checks ----------------------------------------------------------
    if (!tsibble::is_tsibble(data)) {
        rlang::abort("`data` must be a tsibble in the tidy sensor format.")
    }
    if (missing(cols)) {
        rlang::abort(c(
            "Say which sensor columns to use.",
            i = "e.g. `cols = c(acc_x, acc_y, acc_z)`."
        ))
    }

    feature_set <- unique(tolower(feature_set))
    unknown <- setdiff(feature_set, .feature_set_names)
    if (length(unknown)) {
        rlang::abort(c(
            paste0("Unknown `feature_set`: ", paste(unknown, collapse = ", ")),
            i = paste0(
                "Available: ",
                paste(.feature_set_names, collapse = ", ")
            ),
            i = "See feature_sets() for what each contains."
        ))
    }
    features <- .validate_custom_features(features)
    uses_custom <- !is.null(features)
    uses_custom_window <- uses_custom &&
        any(vapply(
            features,
            function(e) inherits(e, "cross_feature") && isTRUE(e$window),
            logical(1)
        ))
    if (length(feature_set) == 0 && !uses_custom) {
        rlang::abort(c(
            "Nothing to calculate.",
            i = "Set `feature_set` (see feature_sets()) and/or `features`, a named list of functions."
        ))
    }

    keys <- tsibble::key_vars(data)
    idx <- tsibble::index_var(data)
    if (length(keys) == 0) {
        rlang::abort(c(
            "`data` needs key column(s) that identify each bout.",
            i = "e.g. `as_tsibble(x, key = c(id, bout), index = sample_in_bout)`."
        ))
    }
    df <- tibble::as_tibble(data)

    sig <- names(tidyselect::eval_select(rlang::enquo(cols), df))
    if (length(sig) == 0) {
        rlang::abort("`cols` selected no columns.")
    }
    if (any(sig %in% c(keys, idx))) {
        rlang::abort("`cols` must be sensor columns, not key or index columns.")
    }
    bad_type <- sig[!vapply(df[sig], is.numeric, logical(1))]
    if (length(bad_type)) {
        rlang::abort(paste0(
            "These `cols` are not numeric: ",
            paste(bad_type, collapse = ", ")
        ))
    }

    if (uses_custom) {
        is_cross <- vapply(
            features,
            inherits,
            logical(1),
            what = "cross_feature"
        )
        for (nm in names(features)[is_cross]) {
            missing_cols <- setdiff(features[[nm]]$cols, sig)
            if (length(missing_cols)) {
                rlang::abort(c(
                    paste0(
                        "features$",
                        nm,
                        " (cross_feature) needs column(s) not in `cols`: ",
                        paste(missing_cols, collapse = ", ")
                    ),
                    i = "Add them to `cols`, or remove this feature."
                ))
            }
        }
    }
    if (isTRUE(catch24) && !"catch22" %in% feature_set) {
        rlang::warn(
            "`catch24 = TRUE` is ignored because \"catch22\" is not in `feature_set`."
        )
    }

    # ---- sensors, roles and the concrete features to compute ---------------------
    sens <- .resolve_sensors(sensors, sig, names(df), feature_set)
    plan <- .plan_features(feature_set, sig, sens$acc)

    uses_window <- any(plan$specs$family == "dba") || uses_custom_window
    uses_freq <- any(plan$specs$family %in% c("freq", "wavelet"))

    fs_ok <- !is.null(fs) &&
        is.numeric(fs) &&
        length(fs) == 1 &&
        !is.na(fs) &&
        fs > 0
    if (!is.null(fs) && !fs_ok) {
        rlang::abort(
            "`fs` must be a single positive number (sampling rate in Hz)."
        )
    }
    if (uses_freq && !fs_ok) {
        rlang::abort(
            "Frequency features (rabc_freq, yu_full, yu_reduced_ear, eikelboom, webb, wavelet) need `fs`, the sampling rate in Hz."
        )
    }
    win_requested <- winlen_dba_s
    if (uses_window) {
        winlen_dba <- .resolve_winlen(winlen_dba, winlen_dba_s, fs, fs_ok)
    } else if (!is.null(winlen_dba) || !is.null(winlen_dba_s)) {
        say(
            "`winlen_dba` / `winlen_dba_s` are ignored: not used by any requested feature."
        )
    }

    # messages (only after every argument check has passed)
    if (sens$defaulted && plan$uses_acc) {
        say(
            "No `sensors` table: treating ",
            paste(sens$acc[[1]]$cols, collapse = ", "),
            " as one accelerometer without roles."
        )
    }
    if (length(sens$flipped)) {
        say(
            "Sign-flipped before computing: ",
            paste(sens$flipped, collapse = ", ")
        )
    }
    if (length(sens$unused)) {
        say(
            "In `sensors` but not selected in `cols` (ignored): ",
            paste(sens$unused, collapse = ", ")
        )
    }
    for (m in plan$messages) {
        say(m)
    }
    if (!is.null(seed)) {
        set.seed(seed)
    }

    # ---- bout structure ----------------------------------------------------------
    df <- dplyr::arrange(df, dplyr::across(dplyr::all_of(c(keys, idx))))
    gid <- vctrs::vec_group_id(df[keys]) # consecutive after the sort above
    n_bouts <- max(gid)
    first_idx <- match(seq_len(n_bouts), gid)

    streams <- lapply(stats::setNames(sig, sig), function(col) {
        unname(split(df[[col]] * sens$sign[[col]], gid))
    })
    bad <- lapply(streams, function(s) {
        vapply(s, function(v) any(!is.finite(v)), logical(1))
    })

    if (uses_window) {
        n_per_bout <- lengths(streams[[1]])
        say(.window_note(
            winlen_dba,
            win_requested,
            if (fs_ok) fs,
            stats::median(n_per_bout)
        ))
        shortest <- min(n_per_bout)
        if (shortest < winlen_dba) {
            rlang::warn(paste0(
                "Some bouts have fewer samples (",
                shortest,
                ") than the window (",
                winlen_dba,
                "); for those bouts the dba-family features",
                if (uses_custom_window) {
                    " and window-using custom features"
                } else {
                    ""
                },
                " will be NA."
            ))
        }
    }

    # ---- key + context columns ---------------------------------------------------
    ctx_candidates <- setdiff(names(df), c(keys, idx, sig))
    is_const <- function(col) {
        v <- df[[col]]
        first <- v[first_idx][gid]
        all(((v == first) %in% TRUE) | (is.na(v) & is.na(first)))
    }
    const <- vapply(ctx_candidates, is_const, logical(1))
    varying <- ctx_candidates[!const]
    is_num <- vapply(df[ctx_candidates], is.numeric, logical(1))
    vary_num <- varying[is_num[varying]]
    vary_oth <- setdiff(varying, vary_num)
    if (length(vary_oth)) {
        rlang::warn(paste0(
            "Dropped context column(s) that change within a bout: ",
            paste(vary_oth, collapse = ", "),
            ". Bout-level values would be ambiguous."
        ))
    }
    if (length(vary_num)) {
        say(
            "Dropped numeric column(s) that vary within bouts (treated as unselected sensor streams): ",
            paste(vary_num, collapse = ", ")
        )
    }
    bout_tbl <- df[first_idx, c(keys, ctx_candidates[const]), drop = FALSE]

    n_req <- nrow(plan$membership)
    n_uni <- length(unique(plan$specs$column[plan$specs$family != "catch22"]))
    say(
        "Calculating features for ",
        format(n_bouts, big.mark = ","),
        " bouts: ",
        paste(c(feature_set, if (uses_custom) "custom"), collapse = ", "),
        if (
            length(feature_set) > 1 &&
                n_uni < sum(plan$membership$family != "catch22")
        ) {
            paste0(
                " (",
                sum(plan$membership$family != "catch22") - n_uni,
                " shared features computed once)"
            )
        } else {
            ""
        }
    )

    # ---- compute, family by family -------------------------------------------------
    sp <- plan$specs
    res <- list()
    if (any(sp$family == "stat")) {
        res <- c(res, .run_stat(sp[sp$family == "stat", ], streams, bad, say))
    }
    if (any(sp$family == "seq")) {
        res <- c(res, .run_seq(sp[sp$family == "seq", ], streams, bad, say))
    }
    if (any(sp$family == "pair")) {
        res <- c(res, .run_pair(sp[sp$family == "pair", ], streams, bad, say))
    }
    if (any(sp$family == "dba")) {
        res <- c(
            res,
            .run_dba(
                sp[sp$family == "dba", ],
                sens$acc,
                streams,
                bad,
                winlen_dba,
                say
            )
        )
    }
    if (any(sp$family == "orient")) {
        res <- c(
            res,
            .run_orient(sp[sp$family == "orient", ], streams, bad, say)
        )
    }
    if (any(sp$family == "freq")) {
        res <- c(
            res,
            .run_freq(sp[sp$family == "freq", ], streams, bad, fs, say)
        )
    }
    if (any(sp$family == "vec")) {
        res <- c(
            res,
            .run_vec(sp[sp$family == "vec", ], sens$acc, streams, bad, say)
        )
    }
    wav_periods <- NULL
    if (any(sp$family == "wavelet")) {
        wav_periods <- .wavelet_periods(fs, wavelet_cmax_s)
        say(
            "Wavelet periods (s): ",
            paste(signif(wav_periods, 3), collapse = ", "),
            " (w0 = ",
            wavelet_w0,
            "); stored in attr(<result>, \"wavelet_periods\")."
        )
        res <- c(
            res,
            .run_wavelet(
                sp[sp$family == "wavelet", ],
                streams,
                bad,
                fs,
                wavelet_w0,
                wav_periods,
                say
            )
        )
    }

    info <- plan$membership[plan$membership$family != "catch22", ]
    if (any(sp$family == "catch22")) {
        c22 <- .run_catch22(streams, bad, catch24, say)
        res <- c(res, c22)
        c22_info <- tibble::tibble(column = names(c22))
        parts <- strsplit(c22_info$column, "__", fixed = TRUE)
        c22_info$feature_set <- "catch22"
        c22_info$family <- "catch22"
        c22_info$stream <- vapply(parts, `[`, character(1), 2)
        c22_info$feature <- vapply(parts, `[`, character(1), 3)
        info <- .ordered_info(info, c22_info, plan$membership)
    }
    if (uses_custom) {
        cust <- .run_custom(
            streams,
            bad,
            features,
            if (uses_window) winlen_dba,
            say
        )
        res <- c(res, as.list(cust))
        parts <- strsplit(names(cust), "__", fixed = TRUE)
        info <- dplyr::bind_rows(
            info,
            tibble::tibble(
                column = names(cust),
                feature_set = "custom",
                family = "custom",
                stream = vapply(parts, `[`, character(1), 2),
                feature = vapply(parts, `[`, character(1), 3)
            )
        )
    }

    col_order <- unique(info$column)
    out <- dplyr::bind_cols(bout_tbl, tibble::as_tibble(res[col_order]))
    attr(out, "feature_info") <- info
    if (!is.null(wav_periods)) {
        attr(out, "wavelet_periods") <- tibble::tibble(
            feature = .wavelet_features,
            period_s = wav_periods,
            freq_hz = 1 / wav_periods
        )
    }
    out
}

#' Pivot the wide feature tibble into a long, theft-style layout
#'
#' Splits `<family>__<stream>__<feature>` column names into three columns.
#' Every other column (keys, context) is kept as an identifier. For set
#' membership, join feature_info(x) on `column`.
#' @param x Output of calc_features().
feature_long <- function(x) {
    n_delim <- lengths(regmatches(
        names(x),
        gregexpr("__", names(x), fixed = TRUE)
    ))
    feat <- names(x)[n_delim == 2]
    if (length(feat) == 0) {
        rlang::abort("No `<family>__<stream>__<feature>` columns found.")
    }
    tidyr::pivot_longer(
        x,
        cols = tidyselect::all_of(feat),
        names_to = c("family", "stream", "feature"),
        names_sep = "__",
        values_to = "value"
    )
}

# =============================================================================
# Planning: sensors -> concrete feature specs
# =============================================================================

# Validate the sensors table; return accelerometer descriptions, signs per
# selected column, and bookkeeping for messages.
.resolve_sensors <- function(sensors, sig, all_cols, feature_set) {
    sign <- stats::setNames(rep(1, length(sig)), sig)
    if (is.null(sensors)) {
        acc_cols <- intersect(c("acc_x", "acc_y", "acc_z"), sig)
        acc <- if (length(acc_cols)) {
            list(.acc_entry(
                "acc",
                c("acc_x", "acc_y", "acc_z"),
                acc_cols,
                roles = character()
            ))
        } else {
            list()
        }
        return(list(
            acc = acc,
            sign = as.list(sign),
            flipped = character(),
            unused = character(),
            defaulted = length(acc) > 0
        ))
    }

    if (!is.data.frame(sensors)) {
        rlang::abort(
            "`sensors` must be a data frame (sensor, type, column, role, sign)."
        )
    }
    allowed <- c("sensor", "type", "column", "role", "sign")
    extra <- setdiff(names(sensors), allowed)
    if (length(extra)) {
        rlang::abort(c(
            paste0(
                "`sensors` has unsupported column(s): ",
                paste(extra, collapse = ", ")
            ),
            i = "Allowed: sensor, type, column, role, sign.",
            i = "Mappings that vary by individual or over time are not supported: calc_features() never re-orients data. Give one mapping per call."
        ))
    }
    need <- setdiff(c("sensor", "type", "column"), names(sensors))
    if (length(need)) {
        rlang::abort(paste0(
            "`sensors` is missing column(s): ",
            paste(need, collapse = ", ")
        ))
    }
    s <- tibble::as_tibble(sensors)
    if (!"role" %in% names(s)) {
        s$role <- NA_character_
    }
    if (!"sign" %in% names(s)) {
        s$sign <- 1
    }
    s$sign[is.na(s$sign)] <- 1
    if (anyNA(s$sensor) || anyNA(s$type) || anyNA(s$column)) {
        rlang::abort("`sensors`: sensor, type and column must not be NA.")
    }
    if (anyDuplicated(s$column)) {
        rlang::abort(paste0(
            "`sensors`: each column may appear once; duplicated: ",
            paste(unique(s$column[duplicated(s$column)]), collapse = ", ")
        ))
    }
    if (!all(s$sign %in% c(1, -1))) {
        rlang::abort("`sensors$sign` must be 1 or -1.")
    }
    missing_cols <- setdiff(s$column, all_cols)
    if (length(missing_cols)) {
        rlang::abort(paste0(
            "`sensors` lists column(s) not in `data`: ",
            paste(missing_cols, collapse = ", ")
        ))
    }
    dup_role <- s[!is.na(s$role), ] |>
        dplyr::count(.data$sensor, .data$role) |>
        dplyr::filter(.data$n > 1)
    if (nrow(dup_role)) {
        rlang::abort(paste0(
            "`sensors`: a role may be used once per sensor; repeated: ",
            paste0(dup_role$sensor, ":", dup_role$role, collapse = ", ")
        ))
    }

    used <- s[s$column %in% sig, ]
    for (i in seq_len(nrow(used))) {
        sign[[used$column[i]]] <- used$sign[i]
    }

    acc <- list()
    for (nm in unique(s$sensor[tolower(s$type) == "accelerometer"])) {
        rows <- s[s$sensor == nm, ]
        pres <- rows$column[rows$column %in% sig]
        if (!length(pres)) {
            next
        }
        rr <- rows[rows$column %in% sig & !is.na(rows$role), ]
        roles <- stats::setNames(rr$column, tolower(rr$role))
        acc[[length(acc) + 1]] <- .acc_entry(nm, rows$column, pres, roles)
    }
    list(
        acc = acc,
        sign = as.list(sign),
        flipped = used$column[used$sign == -1],
        unused = setdiff(s$column, sig),
        defaulted = FALSE
    )
}

.acc_entry <- function(sensor, all_cols, cols, roles) {
    list(
        sensor = sensor,
        all_cols = all_cols,
        cols = all_cols[all_cols %in% cols],
        roles = roles,
        suffix = .axis_suffix(all_cols)
    )
}

# Short axis labels for PDBA names: strip the common prefix (acc_x -> x).
.axis_suffix <- function(cols) {
    if (length(cols) < 2) {
        return(stats::setNames(cols, cols))
    }
    ch <- strsplit(cols, "")
    len <- min(lengths(ch))
    k <- 0
    while (
        k < len && length(unique(vapply(ch, `[`, character(1), k + 1))) == 1
    ) {
        k <- k + 1
    }
    suf <- substring(cols, k + 1)
    if (any(suf == "") || anyDuplicated(suf)) {
        suf <- cols
    }
    stats::setNames(suf, cols)
}

# Pairs in rabc order (xy, yz, xz) for a three-axis sensor; otherwise combn order.
.acc_pairs <- function(a) {
    cand <- if (length(a$all_cols) == 3) {
        list(a$all_cols[1:2], a$all_cols[2:3], a$all_cols[c(1, 3)])
    } else if (length(a$all_cols) >= 2) {
        utils::combn(a$all_cols, 2, simplify = FALSE)
    } else {
        list()
    }
    Filter(function(p) all(p %in% a$cols), cand)
}

.vector_name <- function(feature, a) {
    if (length(a$cols) == 3 && length(a$all_cols) == 3) {
        return(feature)
    }
    prefix <- switch(feature, ODBA = "PDBA", VeDBA = "PVeDBA", paste0("P", feature))
    paste0(prefix, "_", paste(a$suffix[a$cols], collapse = ""))
}

.spec <- function(
    set,
    family,
    feature,
    stream,
    cols,
    out_feature = feature,
    sensor = NA_character_
) {
    base <- feature # tibble() evaluates in order, so capture before `feature` is reused
    tibble::tibble(
        feature_set = set,
        family = family,
        feature = out_feature,
        stream = stream,
        cols = list(cols),
        sensor = sensor,
        base_feature = base
    )
}

# Expand the requested sets into concrete specs; errors for unbuildable sets.
.plan_features <- function(feature_set, sig, acc) {
    if (!length(feature_set)) {
        # custom features only
        empty <- tibble::tibble(
            column = character(),
            feature_set = character(),
            family = character(),
            stream = character(),
            feature = character()
        )
        return(list(
            specs = empty,
            membership = empty,
            messages = character(),
            uses_acc = FALSE
        ))
    }
    reg <- .feature_registry()
    reg <- reg[reg$feature_set %in% feature_set, ]
    reg <- reg[order(match(reg$feature_set, feature_set)), ] # stable: keeps each set's order

    acc_sets <- setdiff(feature_set, c("catch22", "stats", "eikelboom", "wavelet"))
    if (length(acc_sets) && !length(acc)) {
        rlang::abort(c(
            paste0(
                "These sets need an accelerometer: ",
                paste(acc_sets, collapse = ", ")
            ),
            i = "Select accelerometer columns in `cols`, and declare them in `sensors` with type = \"accelerometer\" (or name them acc_x / acc_y / acc_z)."
        ))
    }

    # roles required by role-defined sets
    have_roles <- unique(unlist(lapply(acc, function(a) names(a$roles))))
    for (set in intersect(feature_set, .role_sets)) {
        tg <- reg$target[reg$feature_set == set]
        need <- unique(c(
            sub("role:", "", tg[startsWith(tg, "role:")], fixed = TRUE),
            if ("roles" %in% tg) .body_roles
        ))
        miss <- setdiff(need, have_roles)
        if (length(miss)) {
            rlang::abort(c(
                paste0(
                    "Set \"",
                    set,
                    "\" is defined on body axes and needs role(s): ",
                    paste(miss, collapse = ", ")
                ),
                i = "Pass `sensors` with a `role` column naming surge / sway / heave, and select those columns in `cols`.",
                i = "e.g. tibble::tribble(~sensor, ~type, ~column, ~role, \"acc\", \"accelerometer\", \"acc_z\", \"heave\", ...)"
            ))
        }
    }

    specs <- list()
    msgs <- character()
    for (i in seq_len(nrow(reg))) {
        r <- reg[i, ]
        tg <- r$target
        new <- if (tg == "stream") {
            lapply(sig, function(s) {
                .spec(r$feature_set, r$family, r$feature, s, s)
            })
        } else if (tg == "axis") {
            unlist(
                lapply(acc, function(a) {
                    lapply(a$cols, function(s) {
                        .spec(
                            r$feature_set,
                            r$family,
                            r$feature,
                            s,
                            s,
                            sensor = a$sensor
                        )
                    })
                }),
                recursive = FALSE
            )
        } else if (tg == "pair") {
            unlist(
                lapply(acc, function(a) {
                    lapply(.acc_pairs(a), function(p) {
                        .spec(
                            r$feature_set,
                            r$family,
                            r$feature,
                            paste(p, collapse = "_"),
                            p,
                            sensor = a$sensor
                        )
                    })
                }),
                recursive = FALSE
            )
        } else if (tg == "vector") {
            lapply(acc, function(a) {
                .spec(
                    r$feature_set,
                    r$family,
                    r$feature,
                    paste(a$cols, collapse = "_"),
                    a$cols,
                    .vector_name(r$feature, a),
                    a$sensor
                )
            })
        } else if (startsWith(tg, "role:")) {
            role <- sub("role:", "", tg, fixed = TRUE)
            lapply(
                Filter(function(a) role %in% names(a$roles), acc),
                function(a) {
                    .spec(
                        r$feature_set,
                        r$family,
                        r$feature,
                        a$roles[[role]],
                        a$roles[[role]],
                        sensor = a$sensor
                    )
                }
            )
        } else if (tg == "roles") {
            ok <- Filter(function(a) all(.body_roles %in% names(a$roles)), acc)
            if (!length(ok)) {
                msgs <- c(
                    msgs,
                    paste0(
                        r$feature_set,
                        ": ",
                        r$feature,
                        " skipped -- needs roles surge, sway and heave (see `sensors`)."
                    )
                )
            }
            lapply(ok, function(a) {
                rc <- unname(a$roles[.body_roles])
                .spec(
                    r$feature_set,
                    r$family,
                    r$feature,
                    paste(a$cols[a$cols %in% rc], collapse = "_"),
                    rc,
                    sensor = a$sensor
                )
            })
        }
        specs <- c(specs, new)
    }
    specs <- dplyr::bind_rows(specs)
    if (!nrow(specs)) {
        rlang::abort(
            "The requested sets produce no features with the selected columns."
        )
    }
    specs$column <- ifelse(
        specs$family == "catch22",
        NA_character_,
        paste(specs$family, specs$stream, specs$feature, sep = "__")
    )

    membership <- unique(specs[c(
        "column",
        "feature_set",
        "family",
        "stream",
        "feature"
    )])
    uni <- specs[
        !duplicated(ifelse(
            is.na(specs$column),
            paste0("c22:", specs$stream),
            specs$column
        )),
    ]
    list(
        specs = uni,
        membership = membership,
        messages = unique(msgs),
        uses_acc = any(specs$family %in% c("dba", "orient", "pair")) ||
            length(acc_sets) > 0
    )
}

# Put catch22 rows where catch22 sits in the requested set order.
.ordered_info <- function(info, c22_info, membership) {
    set_order <- unique(membership$feature_set)
    rows <- lapply(set_order, function(s) {
        if (s == "catch22") c22_info else info[info$feature_set == s, ]
    })
    dplyr::bind_rows(rows)
}

# =============================================================================
# Runners: each returns a named list of numeric columns (one value per bout)
# =============================================================================

.cols_to_list <- function(mat) {
    stats::setNames(
        lapply(seq_len(ncol(mat)), function(j) mat[, j]),
        colnames(mat)
    )
}

.report_family <- function(cols, label, say) {
    if (!length(cols)) {
        return(invisible(0))
    }
    m <- do.call(cbind, cols)
    .report_na(m, label, say)
}

.run_stat <- function(specs, streams, bad, say) {
    out <- list()
    for (s in unique(specs$stream)) {
        need <- unique(specs$feature[specs$stream == s])
        S <- streams[[s]]
        mat <- .fill_matrix(
            seq_along(S),
            which(!bad[[s]]),
            function(b) .stat_all(S[[b]])[need],
            need
        )
        colnames(mat) <- paste0("stat__", s, "__", need)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "stat", say)
    out
}

.stat_all <- function(v) {
    m <- mean(v)
    d <- v - m
    m2 <- mean(d^2)
    s2 <- stats::var(v)
    dv <- diff(v)
    mx <- max(v)
    mn <- min(v)
    q <- stats::quantile(v, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
    c(
        mean = m,
        variance = s2,
        sd = sqrt(s2),
        cv = sqrt(s2) / m,
        skew = mean(d^3) / m2^1.5,
        kurtosis = mean(d^4) / m2^2 - 3,
        max = mx,
        min = mn,
        range = mx - mn,
        norm = sqrt(sum(v^2)),
        absdiff_mean = mean(abs(dv)),
        diff_var = stats::var(dv),
        q25 = q[1],
        q50 = q[2],
        q75 = q[3]
    )
}

.run_seq <- function(specs, streams, bad, say) {
    out <- list()
    for (s in unique(specs$stream)) {
        need <- unique(specs$feature[specs$stream == s])
        S <- streams[[s]]
        mat <- .fill_matrix(
            seq_along(S),
            which(!bad[[s]]),
            function(b) .seq_all(S[[b]])[need],
            need
        )
        colnames(mat) <- paste0("seq__", s, "__", need)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "seq", say)
    out
}

# lag-1 autocorrelation, as stats::acf(x, lag.max = 1)$acf[2]
.acf1 <- function(x) {
    d <- x - mean(x)
    sum(d[-1] * d[-length(d)]) / sum(d^2)
}

.seq_all <- function(v) {
    dv <- diff(v)
    sgn <- sign(v - mean(v))
    sgn <- sgn[sgn != 0]
    c(
        acf1 = .acf1(v),
        diff_acf1 = .acf1(dv),
        diff_sd = stats::sd(dv),
        mean_crossings = sum(diff(sgn) != 0),
        arv = mean(abs(v)),
        mean_amplitude = .mean_amplitude(v),
        trend = .trend(v)
    )
}

# Least-squares slope against sample number (units per sample).
.trend <- function(v) {
    t <- seq_along(v) - (length(v) + 1) / 2
    sum(t * (v - mean(v))) / sum(t^2)
}

# Circular variance 1 - |mean resultant|, NA if any angle is NA.
.circvar <- function(theta) {
    if (anyNA(theta)) {
        return(NA_real_)
    }
    1 - sqrt(mean(cos(theta))^2 + mean(sin(theta))^2)
}

# Nathan et al. 2012 features on the vector magnitude q and the direction of
# the acceleration vector (axes in the order given: x, y, z).
.run_vec <- function(specs, acc, streams, bad, say) {
    out <- list()
    for (a in acc) {
        sp <- specs[specs$sensor %in% a$sensor, ]
        if (!nrow(sp)) {
            next
        }
        cols <- a$cols
        n <- length(streams[[cols[1]]])
        ok <- which(!Reduce(`|`, bad[cols]))
        mat <- .fill_matrix(
            seq_len(n),
            ok,
            function(b) {
                ax <- lapply(cols, function(cl) streams[[cl]][[b]])
                q <- sqrt(Reduce(`+`, lapply(ax, `^`, 2)))
                st <- .stat_all(q)
                sq <- .seq_all(q)
                ang <- if (length(ax) == 3) {
                    c(
                        incl_circvar = .circvar(acos(pmin(1, pmax(-1, ax[[3]] / q)))),
                        azim_circvar = .circvar(atan2(ax[[2]], ax[[1]]))
                    )
                } else {
                    c(incl_circvar = NA_real_, azim_circvar = NA_real_)
                }
                c(
                    q_mean = st[["mean"]],
                    q_sd = st[["sd"]],
                    q_skew = st[["skew"]],
                    q_kurtosis = st[["kurtosis"]],
                    q_max = st[["max"]],
                    q_min = st[["min"]],
                    q_acf1 = sq[["acf1"]],
                    q_trend = sq[["trend"]],
                    ang
                )
            },
            .vec_features
        )
        for (k in seq_len(nrow(sp))) {
            out[[paste0("vec__", sp$stream[k], "__", sp$feature[k])]] <- mat[,
                sp$base_feature[k]
            ]
        }
    }
    .report_family(out, "vec", say)
    out
}

# Wavelet periods (s): 15, log-spaced from 2 / fs to cmax_s (BEBE).
.wavelet_periods <- function(fs, cmax_s) {
    cmin <- 2 / fs
    if (!is.numeric(cmax_s) || length(cmax_s) != 1 || cmax_s <= cmin) {
        rlang::abort(paste0(
            "`wavelet_cmax_s` must be a single number above 2 / fs = ",
            signif(cmin, 3),
            " s."
        ))
    }
    cmin * (cmax_s / cmin)^((0:14) / 14)
}

# Mirror-reflected index into 1..n for any integer i (period 2n).
.reflect_idx <- function(i, n) {
    i0 <- (i - 1) %% (2 * n)
    ifelse(i0 < n, i0 + 1, 2 * n - i0)
}

# Mean |CWT| of v at each period: scipy.signal.morlet2 wavelet, "same"
# convolution as scipy.signal.cwt, on the bout padded by reflection.
.cwt_amp <- function(v, fs, w0, periods) {
    n <- length(v)
    vapply(
        periods,
        function(C) {
            s <- w0 * fs * C / (2 * pi)
            M <- ceiling(10 * s) # as scipy: arange(0, 10 s), centred on (10 s - 1) / 2
            x <- (seq_len(M) - 1 - (10 * s - 1) / 2) / s
            psi <- exp(1i * w0 * x) * exp(-0.5 * x^2) * pi^(-0.25) * sqrt(1 / s)
            ker <- rev(Conj(psi))
            P <- M
            xp <- v[.reflect_idx(seq(1 - P, n + P), n)]
            L <- length(xp) + M - 1
            nf <- stats::nextn(L)
            full <- stats::fft(
                stats::fft(c(xp, numeric(nf - length(xp)))) *
                    stats::fft(c(ker, complex(nf - M))),
                inverse = TRUE
            )[seq_len(L)] /
                nf
            same <- full[floor((M - 1) / 2) + seq_along(xp)]
            mean(Mod(same[P + seq_len(n)]))
        },
        numeric(1)
    )
}

.run_wavelet <- function(specs, streams, bad, fs, w0, periods, say) {
    out <- list()
    for (s in unique(specs$stream)) {
        need <- unique(specs$feature[specs$stream == s])
        S <- streams[[s]]
        mat <- .fill_matrix(
            seq_along(S),
            which(!bad[[s]]),
            function(b) {
                stats::setNames(.cwt_amp(S[[b]], fs, w0, periods), .wavelet_features)[need]
            },
            need
        )
        colnames(mat) <- paste0("wavelet__", s, "__", need)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "wavelet", say)
    out
}

# Vaadia et al. 2025 mean_amplitude(), verbatim: mean |height| between
# consecutive turning points. NaN (-> NA) with fewer than two turning points.
.mean_amplitude <- function(x) {
    ext <- which(abs(diff(sign(diff(x)))) == 2) + 1
    mean(abs(x[ext[-1]] - x[ext[-length(ext)]]))
}

# Eikelboom frequency features: FFT of the de-meaned bout, one-sided, no DC.
.fft_all <- function(v, fs) {
    n <- length(v)
    K <- floor(n / 2)
    if (K < 1) {
        return(stats::setNames(
            rep(NA_real_, length(.fft_features)),
            .fft_features
        ))
    }
    X <- stats::fft(v - mean(v))
    mod <- Mod(X[2:(K + 1)]) # bins k = 1..K
    amp <- 2 * mod / n
    if (n %% 2 == 0) {
        amp[K] <- mod[K] / n
    } # Nyquist bin is not doubled
    ord <- order(amp, decreasing = TRUE)[1:5]
    top <- amp[ord]
    frq <- ord * fs / n
    pw <- mod^2
    p <- pw / sum(pw)
    ent <- if (K > 1) -sum(p[p > 0] * log(p[p > 0])) / log(K) else NA_real_
    c(
        stats::setNames(top, paste0("fft_amp", 1:5)),
        stats::setNames(frq, paste0("fft_freq", 1:5)),
        fft_energy = sum(Mod(X[-1])^2) / n^2,
        fft_entropy = ent
    )
}

.run_pair <- function(specs, streams, bad, say) {
    out <- list()
    for (k in which(!duplicated(specs$stream))) {
        p <- specs$cols[[k]]
        st <- specs$stream[k]
        need <- unique(specs$feature[specs$stream == st])
        A <- streams[[p[1]]]
        B <- streams[[p[2]]]
        ok <- which(!(bad[[p[1]]] | bad[[p[2]]]))
        mat <- .fill_matrix(
            seq_along(A),
            ok,
            function(b) {
                a <- A[[b]]
                bb <- B[[b]]
                suppressWarnings(c(
                    cov = stats::cov(a, bb),
                    cor = stats::cor(a, bb),
                    meandiff = mean(a - bb),
                    sddiff = stats::sd(a - bb)
                )[need])
            },
            need
        )
        colnames(mat) <- paste0("pair__", st, "__", need)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "pair", say)
    out
}

# Vector (whole-accelerometer) features computed by .run_dba().
.dba_vector_features <- c("ODBA", "VeDBA", "vecmag_mean", "ODBA_rel")

# Spectral centroid (Hz): amplitude-weighted mean frequency of the one-sided
# spectrum of v - mean(v), DC excluded, true bin frequencies k * fs / n.
.spec_centroid <- function(v, fs) {
    n <- length(v)
    K <- floor(n / 2)
    if (K < 1) {
        return(NA_real_)
    }
    m <- Mod(stats::fft(v - mean(v))[2:(K + 1)])
    if (sum(m) <= 0) {
        return(NA_real_)
    }
    sum(seq_len(K) * fs / n * m) / sum(m)
}

.run_dba <- function(specs, acc, streams, bad, winlen, say) {
    out <- list()
    for (a in acc) {
        sp <- specs[specs$sensor %in% a$sensor, ]
        if (!nrow(sp)) {
            next
        }
        cols <- a$cols
        n <- length(streams[[cols[1]]])
        fn <- function(b) {
            ax <- lapply(cols, function(cl) streams[[cl]][[b]])
            sba <- lapply(ax, .roll_mean, w = winlen)
            dyn <- Map(`-`, ax, sba)
            adb <- lapply(dyn, abs)
            per <- suppressWarnings(unlist(lapply(seq_along(cols), function(j) {
                c(
                    varsba = stats::var(sba[[j]], na.rm = TRUE),
                    vardba = stats::var(adb[[j]], na.rm = TRUE),
                    meandba = mean(adb[[j]], na.rm = TRUE),
                    maxdba = max(adb[[j]], na.rm = TRUE)
                )
            })))
            names(per) <- paste0(rep(cols, each = 4), "__", names(per))
            odba <- mean(Reduce(`+`, adb), na.rm = TRUE)
            vecmag <- mean(sqrt(Reduce(`+`, lapply(ax, `^`, 2))), na.rm = TRUE)
            vec <- c(
                ODBA = odba,
                VeDBA = mean(
                    sqrt(Reduce(`+`, lapply(dyn, `^`, 2))),
                    na.rm = TRUE
                ),
                vecmag_mean = vecmag,
                ODBA_rel = if (is.finite(vecmag) && vecmag > 0) odba / vecmag else NA_real_
            )
            c(per, vec)
        }
        tmpl <- c(
            paste0(
                rep(cols, each = 4),
                "__",
                c("varsba", "vardba", "meandba", "maxdba")
            ),
            .dba_vector_features
        )
        mat <- .fill_matrix(seq_len(n), seq_len(n), fn, tmpl)

        # mask: per-axis features by that axis, vector features by any axis
        any_bad <- Reduce(`|`, bad[cols])
        for (j in seq_along(cols)) {
            mat[bad[[cols[j]]], grepl(paste0("^", cols[j], "__"), tmpl)] <- NA
        }
        mat[any_bad, .dba_vector_features] <- NA

        stream_all <- paste(cols, collapse = "_")
        for (k in seq_len(nrow(sp))) {
            f <- sp$base_feature[k]
            src <- if (f %in% .dba_vector_features) {
                f
            } else {
                paste0(sp$stream[k], "__", f)
            }
            out[[paste0("dba__", sp$stream[k], "__", sp$feature[k])]] <- mat[,
                src
            ]
        }
    }
    .report_family(out, "dba", say)
    out
}

.run_orient <- function(specs, streams, bad, say) {
    out <- list()
    for (k in which(!duplicated(specs$stream))) {
        rc <- specs$cols[[k]] # surge, sway, heave columns
        st <- specs$stream[k]
        need <- unique(specs$feature[specs$stream == st])
        n <- length(streams[[rc[1]]])
        ok <- which(!Reduce(`|`, bad[rc]))
        mat <- .fill_matrix(
            seq_len(n),
            ok,
            function(b) {
                su <- streams[[rc[1]]][[b]]
                sw <- streams[[rc[2]]][[b]]
                hv <- streams[[rc[3]]][[b]]
                pitch <- atan(su / sqrt(sw^2 + hv^2)) * 180 / pi
                roll <- atan(sw / sqrt(su^2 + hv^2)) * 180 / pi
                hz <- sqrt(su^2 + sw^2)
                hz_sd <- sqrt(stats::var(su) + stats::var(sw))
                c(
                    pitch_mean = mean(pitch),
                    pitch_sd = stats::sd(pitch),
                    roll_mean = mean(roll),
                    roll_sd = stats::sd(roll),
                    verthoriz_mean = if (mean(hz) > 0) mean(hv) / mean(hz) else NA_real_,
                    verthoriz_sd = if (is.finite(hz_sd) && hz_sd > 0) stats::sd(hv) / hz_sd else NA_real_
                )[need]
            },
            need
        )
        colnames(mat) <- paste0("orient__", st, "__", need)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "orient", say)
    out
}

.run_freq <- function(specs, streams, bad, fs, say) {
    out <- list()
    for (s in unique(specs$stream)) {
        need <- unique(specs$feature[specs$stream == s])
        S <- streams[[s]]
        mat <- .fill_matrix(
            seq_along(S),
            which(!bad[[s]]),
            function(b) {
                v <- S[[b]]
                out <- numeric(0)
                if (any(need %in% c("freqmain", "freqamp", "entropy"))) {
                    r <- unname(suppressWarnings(.max_freq_amp(v)))
                    out <- c(
                        freqmain = r[1] * fs / length(v),
                        freqamp = r[2],
                        entropy = r[3]
                    )
                }
                if (any(need %in% .fft_features)) {
                    out <- c(out, .fft_all(v, fs))
                }
                if ("spec_centroid" %in% need) {
                    out <- c(out, spec_centroid = .spec_centroid(v, fs))
                }
                out[need]
            },
            need
        )
        colnames(mat) <- paste0("freq__", s, "__", need)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "freq", say)
    out
}

.run_catch22 <- function(streams, bad, catch24, say) {
    fn <- function(v) .catch22_vec(v, catch24)
    tmpl <- names(fn(sin(seq_len(100))))
    out <- list()
    for (col in names(streams)) {
        S <- streams[[col]]
        mat <- .fill_matrix(
            seq_along(S),
            which(!bad[[col]]),
            function(b) fn(S[[b]]),
            tmpl
        )
        colnames(mat) <- paste0("catch22__", col, "__", tmpl)
        out <- c(out, .cols_to_list(mat))
    }
    .report_family(out, "catch22", say)
    out
}

.run_custom <- function(streams, bad, features, winlen_dba, say) {
    is_cross <- vapply(features, inherits, logical(1), what = "cross_feature")
    plain <- features[!is_cross]
    cross <- features[is_cross]
    out <- list()

    # plain functions: applied to every selected stream separately, like catch22
    if (length(plain)) {
        nms <- names(plain)
        fn_all <- function(v) {
            vapply(
                plain,
                function(f) {
                    r <- tryCatch(f(v), error = function(e) NA_real_)
                    if (length(r) != 1 || !is.numeric(r)) {
                        NA_real_
                    } else {
                        as.numeric(r)
                    }
                },
                numeric(1)
            )
        }

        out <- c(
            out,
            lapply(names(streams), function(col) {
                S <- streams[[col]]
                mat <- .fill_matrix(
                    seq_along(S),
                    which(!bad[[col]]),
                    function(b) fn_all(S[[b]]),
                    nms
                )
                colnames(mat) <- paste0("custom__", col, "__", nms)
                .report_na(mat, paste0("custom (", col, ")"), say)
                tibble::as_tibble(mat)
            })
        )
    }

    # cross_feature(): one function call per bout, arguments positional over its cols
    if (length(cross)) {
        n <- length(streams[[1]])
        out <- c(
            out,
            lapply(names(cross), function(nm) {
                e <- cross[[nm]]
                cls <- e$cols
                fn <- function(b) {
                    args <- lapply(cls, function(col) streams[[col]][[b]])
                    if (isTRUE(e$window)) {
                        args <- c(args, list(winlen_dba))
                    }
                    r <- tryCatch(do.call(e$fn, args), error = function(err) {
                        NA_real_
                    })
                    if (length(r) != 1 || !is.numeric(r)) {
                        NA_real_
                    } else {
                        as.numeric(r)
                    }
                }
                bad_any <- Reduce(`|`, bad[cls])
                mat <- .fill_matrix(seq_len(n), which(!bad_any), fn, nm)
                colnames(mat) <- paste0(
                    "custom__",
                    paste(cls, collapse = "_"),
                    "__",
                    nm
                )
                .report_na(
                    mat,
                    paste0(
                        "custom (",
                        nm,
                        ", using ",
                        paste(cls, collapse = ", "),
                        ")"
                    ),
                    say
                )
                tibble::as_tibble(mat)
            })
        )
    }

    dplyr::bind_cols(out)
}

# =============================================================================
# Per-bout helpers
# =============================================================================

.catch22_vec <- function(v, catch24) {
    o <- Rcatch22::catch22_all(v, catch24 = catch24)
    stats::setNames(o$values, o$names)
}

# Centred rolling mean used to split static from dynamic acceleration.
# Same result as zoo::rollapply(v, w, mean, fill = NA, align = "center"),
# via cumulative sums (much faster; checked against zoo for odd and even w).
.roll_mean <- function(v, w) {
    n <- length(v)
    if (n < w) {
        return(rep(NA_real_, n))
    }
    cs <- cumsum(c(0, v))
    m <- (cs[(w + 1):(n + 1)] - cs[1:(n - w + 1)]) / w
    left <- floor((w - 1) / 2)
    out <- rep(NA_real_, n)
    out[(left + 1):(left + length(m))] <- m
    out
}

# Dominant frequency bin, its amplitude, and a spectral-entropy term for one
# detrended series. Follows rabc::max_freq_amp; ties take the first maximum.
.max_freq_amp <- function(v) {
    n <- length(v)
    half <- floor(n / 2)
    if (half < 1) {
        return(rep(NA_real_, 3))
    }
    freq <- abs(stats::fft(stats::lm(as.numeric(v) ~ seq_len(n))$residuals))
    ind <- which.max(freq[seq_len(half)])
    c(ind, freq[ind], entropy::entropy(freq[seq_len(half)])^2 / half)
}

# Resolve the dynamic-acceleration window to a number of samples.
.resolve_winlen <- function(w, w_s, fs, fs_ok) {
    if (!is.null(w) && !is.null(w_s)) {
        rlang::abort(
            "Give either `winlen_dba_s` (seconds) or `winlen_dba` (samples), not both."
        )
    }
    if (is.null(w) && is.null(w_s)) {
        rlang::abort(c(
            "A smoothing window is needed (dba-family features such as ODBA / VeDBA, and/or cross_feature(window = TRUE)).",
            i = "Set it in seconds (needs `fs`): `winlen_dba_s = 1, fs = 20`.",
            i = "Or in samples: `winlen_dba = 21`."
        ))
    }
    if (!is.null(w_s)) {
        if (!is.numeric(w_s) || length(w_s) != 1 || is.na(w_s) || w_s <= 0) {
            rlang::abort(
                "`winlen_dba_s` must be a single positive number of seconds."
            )
        }
        if (!fs_ok) {
            rlang::abort(
                "`winlen_dba_s` needs `fs`, the sampling rate in Hz (e.g. `fs = 20`)."
            )
        }
        n <- 2 * floor(w_s * fs / 2 + 1e-9) + 1 # odd, so the window centres on a sample
        if (n < 3) {
            rlang::abort(paste0(
                w_s,
                " s at ",
                fs,
                " Hz is under 3 samples; use a longer `winlen_dba_s`."
            ))
        }
        return(as.integer(n))
    }
    if (
        !is.numeric(w) || length(w) != 1 || is.na(w) || w < 2 || w != round(w)
    ) {
        rlang::abort(
            "`winlen_dba` must be a whole number of samples >= 2 (e.g. `winlen_dba = 21`)."
        )
    }
    as.integer(w)
}

# One-line description of the resolved window and its edge cost.
.window_note <- function(n, requested_s, fs, median_len) {
    win <- if (is.null(fs)) {
        paste0(n, " samples")
    } else {
        paste0(
            n,
            " samples (",
            format(round(n / fs, 2), nsmall = 2),
            " s at ",
            fs,
            " Hz",
            if (!is.null(requested_s)) {
                paste0("; requested ", requested_s, " s")
            },
            ")"
        )
    }
    lost <- min(1, (n - 1) / median_len)
    paste0(
        "Smoothing window: ",
        win,
        ". Edge NAs remove ",
        round(100 * lost),
        "% of a median-length bout (",
        median_len,
        " samples)."
    )
}

# Bouts x features matrix; rows not in `ok` stay NA; non-finite results -> NA.
.fill_matrix <- function(items, ok, fn, nms) {
    mat <- matrix(
        NA_real_,
        nrow = length(items),
        ncol = length(nms),
        dimnames = list(NULL, nms)
    )
    if (length(ok)) {
        mat[ok, ] <- do.call(rbind, lapply(items[ok], fn))
    }
    mat[!is.finite(mat)] <- NA_real_
    mat
}

.report_na <- function(mat, label, say) {
    n_na <- sum(!stats::complete.cases(mat))
    if (n_na > 0) {
        say(
            label,
            ": ",
            format(n_na, big.mark = ","),
            " of ",
            format(nrow(mat), big.mark = ","),
            " bouts have at least one NA feature (missing/non-finite input or an undefined feature)."
        )
    }
    invisible(n_na)
}

# =============================================================================
# Custom-feature helpers
# =============================================================================

# A single feature computed from SEVERAL streams together (see file header).
# `fn`'s arguments are matched POSITIONALLY to `cols`, in the order given here.
# `window = TRUE` appends the resolved smoothing window (samples) as one more
# positional argument, after the columns: fn(<col1>, ..., <colN>, winlen).
cross_feature <- function(cols, fn, window = FALSE) {
    if (!is.character(cols) || length(cols) == 0 || anyNA(cols)) {
        rlang::abort(
            "`cross_feature()`: `cols` must be a non-empty character vector of column names."
        )
    }
    if (!is.function(fn)) {
        rlang::abort("`cross_feature()`: `fn` must be a function.")
    }
    if (!is.logical(window) || length(window) != 1 || is.na(window)) {
        rlang::abort("`cross_feature()`: `window` must be TRUE or FALSE.")
    }
    structure(
        list(cols = cols, fn = fn, window = window),
        class = "cross_feature"
    )
}

# The exact centred rolling mean the dba family uses to split static from
# dynamic acceleration -- exported so a custom cross_feature(window = TRUE) can
# build the same split. NA at both edges ((winlen - 1) / 2 samples per side).
roll_static <- function(v, winlen) .roll_mean(v, winlen)

# A named list of functions and/or cross_feature() entries, or NULL.
.validate_custom_features <- function(features) {
    if (is.null(features)) {
        return(NULL)
    }
    if (!is.list(features) || length(features) == 0) {
        rlang::abort(
            "`features` must be a named list of functions and/or cross_feature() entries, e.g. `list(mean = mean, sd = sd)`."
        )
    }
    nms <- names(features)
    if (is.null(nms) || any(nms == "") || anyDuplicated(nms)) {
        rlang::abort(
            "`features` must be a named list with unique, non-empty names."
        )
    }
    is_cross <- vapply(features, inherits, logical(1), what = "cross_feature")
    is_fn <- vapply(features, is.function, logical(1))
    bad <- nms[!is_cross & !is_fn]
    if (length(bad)) {
        rlang::abort(paste0(
            "These `features` entries are neither functions nor cross_feature(): ",
            paste(bad, collapse = ", ")
        ))
    }
    for (i in which(is_cross)) {
        ent <- features[[i]]
        fm <- formals(ent$fn)
        need <- length(ent$cols) + if (isTRUE(ent$window)) 1L else 0L
        if (!"..." %in% names(fm) && length(fm) < need) {
            rlang::abort(paste0(
                "features$",
                nms[i],
                ": cross_feature() needs ",
                need,
                " argument(s) (",
                length(ent$cols),
                " column(s)",
                if (isTRUE(ent$window)) " + the smoothing window" else "",
                ") but its function takes only ",
                length(fm),
                "."
            ))
        }
    }
    features
}
