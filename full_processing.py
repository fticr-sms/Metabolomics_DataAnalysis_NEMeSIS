import numpy as np
import pandas as pd 
import scipy as sp
from scipy.fft import fft, rfft, irfft
from scipy.signal import windows as _w
from scipy.optimize import minimize_scalar
import os
import warnings
import xml.etree.ElementTree as ET
import matplotlib.pyplot as plt
import pyopenms as oms

# Reading Bruker .d files

def get_data(path_dir1):
    """
    Takes the path to a Bruker raw data .d file and extracts the FID and processing parameters
    """

    method = [f for f in os.listdir(path_dir1) if f.endswith('.m')]
    if len(method) != 1:
        raise Exception("Path to method file is ambiguous")
    else:
        path_dir2 = os.path.join(path_dir1, method[0])
        m_file = [f for f in os.listdir(path_dir2) if f.endswith('.method')]
        if len(m_file) != 1:
            raise Exception("Path to method file is ambiguous")
        else:
            path_to_method = os.path.join(path_dir2, m_file[0])
            #print("Path to method:", path_to_method)
            tree = ET.parse(path_to_method)
            root = tree.getroot()
            #paramlist = root.find('paramlist')
            #print([t.attrib['name'] for t in list(paramlist)])
            ML1 = np.float64(root.find("paramlist/param[@name='ML1']/value").text)
            ML2 = np.float64(root.find("paramlist/param[@name='ML2']/value").text)
            ML3 = np.float64(root.find("paramlist/param[@name='ML3']/value").text)
            SW_h = np.float64(root.find("paramlist/param[@name='SW_h']/value").text)

            # Reading FID data
            fid = np.fromfile(os.path.join(path_dir1, 'fid'), dtype=np.int32)
            #print(fid)
            #print('FID length:', len(fid))

            data = {'FID': fid, 'ML1': ML1, 'ML2': ML2, 'ML3': ML3, 'SW_h': SW_h}

            return data

# Apodization functions

_ALIASES = {
"boxcar": "none", "rectangular": "none",
"hanning": "hann", "sine-squared": "hann", "sine-bell-squared": "hann",
"kilgour": "hann", "asymmetric-hann": "hann",
"sine-bell": "sine", "half-sine": "sine", "full-sine": "sine",
"blackmanharris": "blackman-harris",
"triangular": "bartlett",
    }

WINDOWS = (
"none",             # aliases: boxcar, rectangular
"hann",             # aliases: hanning, sine-squared, kilgour (tunable hann)
"hamming",
"blackman",
"blackman-harris",
"kaiser",           # tunable via beta
"sine",             # aliases: sine-bell, half-sine. at F = 0 it becomes cosine
"bartlett",
"welch",
"tukey",            # tunable via tukey_alpha
"gaussian",         # tunable via std_frac
)


def apodize(fid: np.ndarray, function: str = "sine", F: float = 0.5, beta: float = np.pi, tukey_alpha: float = 0.1, std_frac: float = 0.15):
    """Apply one of several possible apodization functions to the transient.
       - fid: The transient data to be apodized.
       - function: The apodization function to apply. 'none', 'hann', 'hamming', 
                   'blackman', 'blackman-harris', 'kaiser', 'sine', 'bartlett', 
                   'welch', 'tukey', or 'gaussian'. Aliases are also accepted.
       - F: The position of the window maximum as a fraction of transient length.
            The name is taken from kilgour and van orden, 2015. but it applies to all functions. 
            F = 0.5 is symmetric, F = 0.0 is falling half only.
       - beta: The shape parameter for the kaiser apodization function.
               0 = boxcar, ~4 ~ sine bell, ~6 ~ Hann-width but 12 dB lower sidelobes, ~8.6 ~ Blackman, 14 = very low sidelobes. 
               Values under 4 usually preferred for untargeted metabolomics.
       - tukey_alpha: Fraction of the window that is tapered in tukey apodization (0 = boxcar, 1 = Hann).
       - std_frac: Parameter for gaussian apodization, the standard deviation (sigma) as a fraction of the window length. 
    """
    # Determine the length of the input transient and normalize the function name
    n = len(fid)
    f = function.strip().lower().replace("_", "-")
    f = _ALIASES.get(f, f)


    # See if parameters are valid, and raise an error if not.
    if f not in WINDOWS:
        raise ValueError(
            f"Unknown apodization function {function!r}. "
            f"Valid options: {', '.join(WINDOWS)} "
            f"(plus aliases {', '.join(sorted(_ALIASES))})"
        )
    if not 0.0 <= F <= 0.5:
        raise ValueError("The value of F must be between 0.0 and 0.5")

    # Base shapes: each returns a symmetric window of length m, indices 0..m-1
    def _bases(beta: float, tukey_alpha: float, std_frac: float):
        return {
            "none": lambda m: np.ones(m),
            "hann": np.hanning,
            "hamming": np.hamming,
            "blackman": np.blackman,
            "blackman-harris": lambda m: _w.blackmanharris(m, sym=True),
            "kaiser": lambda m: np.kaiser(m, beta),
            "sine": lambda m: np.sin(np.pi * np.arange(m) / (m - 1)) if m > 1 else np.ones(1),
            "bartlett": np.bartlett,
            "welch": lambda m: 1.0 - ((np.arange(m) - (m - 1) / 2) / ((m - 1) / 2)) ** 2
                            if m > 1 else np.ones(1),
            "tukey": lambda m: _w.tukey(m, alpha=tukey_alpha, sym=True),
            "gaussian": lambda m: _w.gaussian(m, std=std_frac * m, sym=True),
        }
    
    # Place the maximum of base at index round(F*(n-1)), keeping both ends zero
    def _splice(base, n: int, F: float) -> np.ndarray:
        if F == 0.5:
            return base(n)                      
        j = int(round(F * (n - 1)))             # index of the maximum
        fall = base(2 * (n - 1 - j) + 1)[n - 1 - j:]
        if j == 0:
            return fall
        return np.concatenate([base(2 * j + 1)[:j], fall])

    window = _splice(_bases(beta, tukey_alpha, std_frac)[f], n, F)

    return fid * window

# Intensities and frequencies calculation

def fid_to_complex(fid_apo: np.ndarray, zp_factor: int = 4):
    """Compute the zero-padded FFT of the (apodized) transient and return the complex spectrum.
       - fid_apo: The (apodized) transient data.
       - zp_factor: The factor by which to zero-pad the transient before FFT.
       Padding acts as a natural interpolation that makes peak picking possible in a complex spectrum.
       The FFT of a real transient is symmetrical, with identical peaks on both sides representing
       the same chemical entities, so only the first (positive-frequency) half is kept. rfft computes
       only that half, which halves time and memory compared to a full fft.
       The array is inverted to be consistent with calculate_frequencies (higher frequencies first).
       The real and imaginary parts carry the phase information needed for absorption mode;
       magnitude mode only uses their absolute value (see fid_to_ints).
    """
    n = len(fid_apo) * zp_factor
    spec = rfft(fid_apo, n)[:n // 2]

    return spec[::-1] # Inverting the array to be consistent with masses and frequencies


def fid_to_ints(fid_apo: np.ndarray, zp_factor: int=15):
    """Magnitude-mode intensities: the absolute value of the complex spectrum from fid_to_complex.
       - fid_apo: The (apodized) transient data.
       - zp_factor: The factor by which to zero-pad the transient before FFT.
    """
    return np.abs(fid_to_complex(fid_apo, zp_factor=zp_factor))

def calculate_frequencies(ints: np.ndarray, sw_h: float):
    """
    Calculate frequency axis
    
    ints: array of intensities (output of fid_to_ints). 
    sw_h: spectral width in Hz
    """
    n_points = len(ints)
    # Frequency spacing
    df = sw_h / n_points
    
    # Frequency array 
    frequencies = np.arange(n_points) * df

    frequencies = frequencies[::-1] # Inverting the array so that higher frequencies (smaller m/z) appear first
    
    return frequencies


# Mass calibration (spectra may still require re-calibration with one or more known peaks)

def mz_from_frequency(frequencies, ML1: float, ML2: float, ML3: float = 0.0):
    """
    Apply the Bruker FT-ICR calibration equation

        m/z = ML1 / (f + ML2) + ML3 / (f + ML2)**2

    ML3 is zero on most files, in which case the second term vanishes.
    """
    x = np.asarray(frequencies, dtype=np.float64) + ML2
    x = np.where(x == 0, 1e-10, x)
    if ML3 != 0.0:
        return ML1 / x + ML3 / x ** 2
    return ML1 / x
 
 
def ppm_error(mz_obs, mz_ref):
    """
    Calculate mass error in ppm of the observed mass:
        error_ppm = (mz_obs - mz_ref) / mz_obs * 1e6
    """
    mz_obs = np.asarray(mz_obs, dtype=np.float64)
    return (mz_obs - np.asarray(mz_ref, dtype=np.float64)) / mz_obs * 1e6


def frequency_from_mz(mz, ML1: float, ML2: float, ML3: float = 0.0):
    """
    Inverse of the calibration equation.
    """
    mz = np.asarray(mz, dtype=np.float64)
    if ML3 == 0.0:
        x = ML1 / mz
    else:
        x = (ML1 + np.sqrt(ML1 ** 2 + 4.0 * mz * ML3)) / (2.0 * mz)
    return x - ML2


def get_raw_mzs(spectrum: dict):
    """
    Derive the profile m/z axis from the stored frequencies and the calibration
    coefficients in the spectrum dictionary.
    """
    return mz_from_frequency(spectrum['freqs'], spectrum['ML1'],
                             spectrum['ML2'], spectrum['ML3'])


def _mz_range_mask(freqs: np.ndarray, mz_range, ML1: float, ML2: float, ML3: float, sw_h: float):
    """
    Boolean mask selecting the frequencies inside mz_range, plus the same bounds in Hz.
    With mz_range=None every point is kept and the bounds are None.
    Shared by magnitude_spectrum and absorption_spectrum.
    """
    if mz_range is None:
        return np.ones(freqs.size, dtype=bool), None

    mz_low, mz_high = float(mz_range[0]), float(mz_range[1])
    if not mz_low < mz_high:
        raise ValueError("mz_range must be (min_mz, max_mz) with min_mz < max_mz")
    f_at_low_mz = frequency_from_mz(mz_low, ML1, ML2, ML3)
    f_at_high_mz = frequency_from_mz(mz_high, ML1, ML2, ML3)
    keep = (freqs >= f_at_high_mz) & (freqs <= f_at_low_mz)

    if not keep.any():
        raise ValueError(f"mz_range {mz_range} leaves no points; the acquisition "
                         f"covers m/z {mz_from_frequency(sw_h, ML1, ML2, ML3):.3f} upwards")

    return keep, (float(f_at_high_mz), float(f_at_low_mz))


# Wrapper function (takes initial .d file as input and returns mass spectrum as a dictionary)

def magnitude_spectrum(path_dir: str, apodization_function: str = "sine", F: float = 0.5, beta: float = np.pi, tukey_alpha: float = 0.1, std_frac: float = 0.15, zp_factor: int = 4, mz_range: tuple = None):
    """
    Build a magnitude-mode spectrum as a dictionary from a Bruker .d file.
    (Called raw_spectrum before the absorption-mode functions were added.)

    - mz_range: (min_mz, max_mz) of the acquisition/analysis.
      Later filtering is also possible with filter_spectrum()

    See other functions for the remaining parameters.
    """

    data = get_data(path_dir)

    fid = data['FID']
    ML1 = data['ML1']
    ML2 = data['ML2']
    ML3 = data['ML3']
    sw_h = data['SW_h']

    # Apodization
    fid_apo = apodize(fid, function=apodization_function, F=F, beta=beta, tukey_alpha=tukey_alpha, std_frac=std_frac)

    # Calculate intensities
    ints = fid_to_ints(fid_apo, zp_factor=zp_factor)

    # Calculate frequencies
    freqs = calculate_frequencies(ints, sw_h)

    # Convert m/z bounds to frequency bounds and determine freq to keep
    keep, f_bounds = _mz_range_mask(freqs, mz_range, ML1, ML2, ML3, sw_h)

    # Apply the bounds to both freqs and ints
    freqs, ints = freqs[keep], ints[keep]

    # Build spectrum dictionary (intensity, frequencies, apodization function and parameters for reference)
    spectrum = {'raw_ints': ints,
                'freqs': freqs,
                'mode': 'magnitude',
                'ML1': ML1,
                'ML2': ML2,
                'ML3': ML3,
                'apodization_function': apodization_function,
                'F': F,
                'beta': beta,
                'tukey_alpha': tukey_alpha,
                'std_frac': std_frac,
                'zp_factor': zp_factor,
                'mz_range': mz_range,       # as supplied, None if not trimmed
                'f_range': f_bounds,        # the same bounds in Hz, None if not trimmed
                'SW_h': sw_h}

    return spectrum


### PyOpenMS centroiding

  
def pyopenms_centroiding(raw_spectrum: dict, snr: float = 3.0, mre: int = 5, spd: float = 5.0,
                         spacing_difference_gap: float = 4.0, missing: int = 1,
                         report_FWHM: bool = True, report_FWHM_unit: str = 'relative',
                         sn_max_intensity: int = -1, sn_auto_max_stdev_factor: float = 3.0,
                         sn_auto_max_percentile: int = 95, sn_auto_mode: int = 0,
                         sn_win_len: float = 200.0, sn_bin_count: int = 30,
                         sn_noise_for_empty_window: float = 1e20,
                         sn_write_log_messages: bool = True):
    """
    Centroid the spectrum using PyOpenMS.
 
    raw_spectrum: dictionary from the previous processing steps.
 
    PeakPickerHiRes parameters:
      snr: Signal-to-noise threshold for peak picking. 0 disables the filter.
      mre: 'SignalToNoise:min_required_elements', minimum number of raw points
           a noise-estimation window must hold. A window with fewer is assigned
           sn_noise_for_empty_window, which discards every peak inside it.
      spd: 'spacing_difference', maximum allowed spacing to the next raw point,
           in multiples of the minimal spacing at the apex, for the peak to be
           extended in that direction.
      spacing_difference_gap: spacing, in multiples of the minimal spacing, above
           which the flank is treated as a gap and the peak is stopped.
      missing: number of consecutive missing points tolerated on a flank.
      report_FWHM: attach the peak widths to the result ('cent_fwhm').
      report_FWHM_unit: 'relative' (ppm) or 'absolute' (Da).
      sn_*: the remaining SignalToNoise sub-parameters.
 
    Returns the spectrum dictionary with the centroid arrays and the peak
    picking parameters added. 
    """
    if report_FWHM_unit not in ('relative', 'absolute'):
        raise ValueError("report_FWHM_unit must be 'relative' or 'absolute'")
 
    # Create a PyOpenMS spectrum object.
    raw_mzs = get_raw_mzs(raw_spectrum) # Calculate masses from freqs
    oms_spectrum = oms.MSSpectrum() 
    oms_spectrum.setMSLevel(1) # This software is for MS1 data only, so this is hardcoded
    oms_spectrum.set_peaks((np.ascontiguousarray(raw_mzs, dtype=np.float64),
                            np.ascontiguousarray(raw_spectrum['raw_ints'], dtype=np.float64)))
    if not oms_spectrum.isSorted():
        raise ValueError("The m/z axis handed to PeakPickerHiRes is not ascending")
 
    # Create a peak picker object
    peak_picker = oms.PeakPickerHiRes()
    picked_spectrum = oms.MSSpectrum()
 
    # Set parameters for the peak picker
    params = peak_picker.getParameters()
    params.setValue("signal_to_noise", float(snr))
    params.setValue("spacing_difference", float(spd))
    params.setValue("spacing_difference_gap", float(spacing_difference_gap))
    params.setValue("missing", int(missing))
    params.setValue("ms_levels", [1])
    params.setValue("report_FWHM", "true" if report_FWHM else "false")
    params.setValue("report_FWHM_unit", report_FWHM_unit)
    params.setValue("SignalToNoise:max_intensity", sn_max_intensity)
    params.setValue("SignalToNoise:auto_max_stdev_factor", sn_auto_max_stdev_factor)
    params.setValue("SignalToNoise:auto_max_percentile", sn_auto_max_percentile)
    params.setValue("SignalToNoise:auto_mode", sn_auto_mode)
    params.setValue("SignalToNoise:win_len", sn_win_len)
    params.setValue("SignalToNoise:bin_count", sn_bin_count)
    params.setValue("SignalToNoise:min_required_elements", mre)
    params.setValue("SignalToNoise:noise_for_empty_window", sn_noise_for_empty_window)
    params.setValue("SignalToNoise:write_log_messages", "true" if sn_write_log_messages else "false")
    peak_picker.setParameters(params)
 
    # Perform peak picking
    peak_picker.pick(oms_spectrum, picked_spectrum)
 
    # Extract m/z and intensity from the picked spectrum
    centroids_mzs, centroids_ints = picked_spectrum.get_peaks()
 
    # Extract the peak widths. PeakPickerHiRes returns them in a float data
    # array named 'FWHM_ppm' when the unit is relative and 'FWHM' when absolute
    centroids_fwhm = None
    if report_FWHM:
        fwhm_name = 'FWHM_ppm' if report_FWHM_unit == 'relative' else 'FWHM'
        for array in picked_spectrum.getFloatDataArrays():
            name = array.getName()
            if isinstance(name, bytes):
                name = name.decode()
            if name == fwhm_name:
                centroids_fwhm = np.asarray(array.get_data(), dtype=np.float64)
                break
        if centroids_fwhm is None:
            raise RuntimeError(
                f"report_FWHM is on but PeakPickerHiRes returned no {fwhm_name!r} "
                f"array (found: {[a.getName() for a in picked_spectrum.getFloatDataArrays()]})")
        if centroids_fwhm.size != centroids_mzs.size:
            raise RuntimeError(
                f"the {fwhm_name!r} array holds {centroids_fwhm.size} values but "
                f"{centroids_mzs.size} centroids were picked")
 
    # Calculate frequencies for the centroided m/z values
    centroids_freqs = frequency_from_mz(centroids_mzs, raw_spectrum['ML1'], raw_spectrum['ML2'], raw_spectrum['ML3'])
 
    # Build centroided spectrum dictionary. Processing parameters are saved for future reference
    spectrum = dict(raw_spectrum)
    spectrum.update({
        'cent_mzs': centroids_mzs,
        'cent_ints': centroids_ints,
        'cent_freqs': centroids_freqs,
        'cent_fwhm': centroids_fwhm,
        'snr': snr,
        'mre': mre,
        'spd': spd,
        'spacing_difference_gap': spacing_difference_gap,
        'missing': missing,
        'report_FWHM': report_FWHM,
        'report_FWHM_unit': report_FWHM_unit,
        'sn_max_intensity': sn_max_intensity,
        'sn_auto_max_stdev_factor': sn_auto_max_stdev_factor,
        'sn_auto_max_percentile': sn_auto_max_percentile,
        'sn_auto_mode': sn_auto_mode,
        'sn_win_len': sn_win_len,
        'sn_bin_count': sn_bin_count,
        'sn_noise_for_empty_window': sn_noise_for_empty_window,
        'sn_write_log_messages': sn_write_log_messages
    })
 
    return spectrum


def get_cent_mzs(spectrum: dict):
    """
    Derive the centroid m/z axis from the stored frequencies and the calibration
    coefficients currently held in the spectrum dictionary.

    The m/z axis is deliberately not stored: it is a function of 'cent_freqs' and
    (ML1, ML2, ML3), so recomputing it here guarantees it always matches the
    coefficients in the dictionary, including after a re-calibration.
    """
    return mz_from_frequency(spectrum['cent_freqs'], spectrum['ML1'],
                             spectrum['ML2'], spectrum['ML3'])


_CAL_MODES = {'ML1': 1, 'ML1+ML2': 2}


def match_calibrants(spectrum: dict, mz_ref, tol_ppm: float = 3.0,
                     min_intensity: float = None, min_rel_intensity: float = 0.0):
    """
    List every centroid lying within `tol_ppm` of each reference mass.

    - spectrum : dictionary produced by pyopenms_centroiding.
    - mz_ref   : theoretical m/z of the calibrants.
    - tol_ppm  : matching tolerance. 
    - min_intensity, min_rel_intensity : optional intensity thresholds, the
                 latter as a fraction of the base peak.

    Returns a dict:
      'mz_ref'       : array of the reference masses, in the order given
      'candidates'   : list, one entry per reference mass, each a dict of arrays
                       ('index', 'mz', 'frequency', 'intensity', 'fwhm',
                       'error_ppm') sorted by |error_ppm|
      'n_candidates' : number of candidates found for each reference mass
      'unmatched'    : reference masses with no candidate at all
      'tol_ppm'      : the tolerance used
      'fwhm_unit'    : 'relative' (ppm) or 'absolute' (Da), or None if the
                       spectrum carries no peak widths
    """

    mz_ref = np.atleast_1d(np.asarray(mz_ref, dtype=np.float64))

    cent_freqs = spectrum['cent_freqs']
    cent_ints = spectrum['cent_ints']

    fwhm = spectrum.get('cent_fwhm')
    fwhm = fwhm if fwhm is not None else None
    fwhm_unit = spectrum.get('report_FWHM_unit') if fwhm is not None else None

    mz_axis = mz_from_frequency(cent_freqs, spectrum['ML1'], spectrum['ML2'],
                                spectrum['ML3'])

    thr = 0.0
    if min_rel_intensity:
        thr = float(min_rel_intensity) * float(cent_ints.max())
    if min_intensity is not None:
        thr = max(thr, float(min_intensity))

    candidates, n_cand, unmatched = [], [], []

    for mz_t in mz_ref:
        err = ppm_error(mz_axis, mz_t)
        hit = np.flatnonzero((np.abs(err) < tol_ppm) & (cent_ints > thr)) # see which peaks are matches
        hit = hit[np.argsort(np.abs(err[hit]))] # smallest errors first
        candidates.append({
            'index': hit,
            'mz': mz_axis[hit],
            'frequency': cent_freqs[hit],
            'intensity': cent_ints[hit],
            'fwhm': fwhm[hit] if fwhm is not None else np.full(hit.size, np.nan),
            'error_ppm': err[hit],
        })
        n_cand.append(hit.size)
        if hit.size == 0:
            unmatched.append(float(mz_t))

    return {
        'mz_ref': mz_ref,
        'candidates': candidates,
        'n_candidates': np.asarray(n_cand, dtype=int),
        'unmatched': unmatched,
        'tol_ppm': float(tol_ppm),
        'fwhm_unit': fwhm_unit,
    }


def calibrants_table(matched: dict):
    """
    Flatten the output of match_calibrants into a DataFrame, one row per
    candidate, for inspection before choosing. 'position' is the number to pass
    in `selection` to override the default (position 0, the lowest error).
    """
    rows = []
    for i, (mz_t, c) in enumerate(zip(matched['mz_ref'], matched['candidates'])):
        if c['index'].size == 0:
            rows.append({'calibrant': i, 'mz_ref': mz_t, 'position': np.nan,
                         'centroid': np.nan, 'mz_obs': np.nan, 'error_ppm': np.nan,
                         'intensity': np.nan, 'fwhm': np.nan, 'default': False})
            continue
        for pos in range(c['index'].size):
            rows.append({'calibrant': i, 'mz_ref': mz_t, 'position': pos,
                         'centroid': c['index'][pos], 'mz_obs': c['mz'][pos],
                         'error_ppm': c['error_ppm'][pos],
                         'intensity': c['intensity'][pos], 'fwhm': c['fwhm'][pos],
                         'default': pos == 0})
    return pd.DataFrame(rows)


def select_calibrants(matched: dict, selection=None):
    """
    Reduce the candidate lists to one centroid per reference mass.

    - selection : None to take the lowest-error candidate for every reference
                  mass, or a dict {calibrant_index: candidate_position}, or a
                  sequence of positions with one entry per reference mass.
                  Positions refer to the ordering from match_calibrants, so 0 is
                  the closest peak, 1 the next closest, and so on.

    Reference masses with no candidate are dropped and listed in 'unmatched'.
    """
    n_ref = matched['mz_ref'].size
    if selection is None:
        sel = {}
    elif isinstance(selection, dict):
        sel = {int(k): int(v) for k, v in selection.items()}
    else:
        seq = list(selection)
        if len(seq) != n_ref:
            raise ValueError(f"selection has {len(seq)} entries but there are "
                             f"{n_ref} reference masses")
        sel = {i: int(p) for i, p in enumerate(seq)}
    for i in sel:
        if not 0 <= i < n_ref:
            raise ValueError(f"selection refers to calibrant {i}, which does not exist")

    mz_ref, f_obs, mz_obs, err, amp, width, idx, pos_used = [], [], [], [], [], [], [], []
    unmatched = []

    for i, (mz_t, c) in enumerate(zip(matched['mz_ref'], matched['candidates'])):
        if c['index'].size == 0:
            unmatched.append(float(mz_t))
            continue
        p = sel.get(i, 0)
        if not 0 <= p < c['index'].size:
            raise ValueError(
                f"calibrant {i} (m/z {mz_t:.6f}) has {c['index'].size} candidate(s) "
                f"within {matched['tol_ppm']:g} ppm, so position {p} does not exist")
        mz_ref.append(float(mz_t)); f_obs.append(float(c['frequency'][p]))
        mz_obs.append(float(c['mz'][p])); err.append(float(c['error_ppm'][p]))
        amp.append(float(c['intensity'][p])); width.append(float(c['fwhm'][p]))
        idx.append(int(c['index'][p])); pos_used.append(p)

    return {
        'mz_ref': np.asarray(mz_ref), 'f_obs': np.asarray(f_obs),
        'mz_obs': np.asarray(mz_obs), 'error_ppm': np.asarray(err),
        'intensity': np.asarray(amp), 'fwhm': np.asarray(width),
        'index': np.asarray(idx, dtype=int),
        'position': np.asarray(pos_used, dtype=int),
        'unmatched': unmatched,
    }


def fit_calibration(f_obs, mz_ref, ML1: float, ML2: float, ML3: float = 0.0,
                    mode: str = 'auto'):
    """
    Re-calculate the calibration coefficients so that the calibrant masses
    match the expected ones by the equation:

        m/z = ML1 / (f + ML2) + ML3 / (f + ML2)**2

    - mode : 'ML1'      -> scale factor only; 1 calibrant is enough
             'ML1+ML2'  -> scale and frequency offset; needs >= 2 calibrants
             'auto'     -> 'ML1' for a single calibrant, 'ML1+ML2' otherwise
    - ML3 is never fitted. The function returns it unchanged.
    """

    # normalizing and validating the inputs
    f_obs = np.atleast_1d(np.asarray(f_obs, dtype=np.float64)) 
    mz_ref = np.atleast_1d(np.asarray(mz_ref, dtype=np.float64)) # forces 1d arrays insteasd of floats, useful for report
    if f_obs.size != mz_ref.size:
        raise ValueError("f_obs and mz_ref must have the same length")
    n = f_obs.size
    if n == 0:
        raise ValueError("No calibrants were provided")
    if not np.all(np.isfinite(f_obs)) or not np.all(np.isfinite(mz_ref)):
        raise ValueError("non-finite value among the calibrant frequencies or masses")
    if np.any(mz_ref <= 0):
        raise ValueError("reference masses must be positive")

    # determining which coefficients o fit
    if mode == 'auto':
        mode = 'ML1' if n == 1 else 'ML1+ML2'
    if mode not in _CAL_MODES:
        raise ValueError(f"Unknown mode {mode!r}. Valid options: "
                         f"{', '.join(_CAL_MODES)} (ML3 is never fitted)")
    n_par = _CAL_MODES[mode]
    if n < n_par:
        raise ValueError(f"mode {mode!r} needs at least {n_par} calibrants, got {n}")

    # calculating pre-recalibration errors
    err_before = ppm_error(mz_from_frequency(f_obs, ML1, ML2, ML3), mz_ref)

    # decomposing the equation and taking ML3 out of the way
    x_in = f_obs + ML2
    mz_lin = mz_ref - (ML3 / x_in**2 if ML3 else 0.0)

    # solving
    if mode == 'ML1':
        # ML2 is frozen, so assuming only one calibrant:
        #   ML1 = mz_ref * (f_obs + ML2)
        # If there is more than one calibrant, the optimal
        # solution will be the mean. 
        ML1_new = float(np.mean(mz_lin * x_in))
        ML2_new = float(ML2)
    else:
        # Multiplying mz_lin = ML1/(f + ML2) through by (f + ML2):
        #     mz_lin*f = ML1 - mz_lin*ML2
        #     mz_lin*f = ML1*1 + ML2*(-mz_lin) 
        # In matrix form, the equations system can be written as A*x = y
        # where x is the column of unknowns (ML1 and ML2) and A is the
        # coefficients they are multiplied for (1 for ML1 and -mz_lin for
        # ML2). y is the column of known terms (mz_lin*f)

        if np.unique(mz_ref).size < 2:
            raise ValueError("ML1+ML2 needs at least two distinct reference masses")
        
        A = np.column_stack([np.ones(n), -mz_lin])
        y = mz_lin * f_obs
        sol, *_ = np.linalg.lstsq(A, y, rcond=None)

        ML1_new, ML2_new = float(sol[0]), float(sol[1])

    # calculating post-recalibration errors
    err_after = ppm_error(mz_from_frequency(f_obs, ML1_new, ML2_new, ML3), mz_ref)

    # assembling dictionary
    return {
        'ML1': ML1_new,
        'ML2': ML2_new,
        'ML3': float(ML3),                     # carried through, never fitted
        'mode': mode,
        'n_ref': int(n),
        'mz_ref': mz_ref,
        'f_obs': f_obs,
        'error_ppm_before': err_before,
        'error_ppm_after': err_after,
        'rms_ppm_before': float(np.sqrt(np.mean(err_before ** 2))),
        'rms_ppm_after': float(np.sqrt(np.mean(err_after ** 2))),
        'max_abs_ppm_after': float(np.max(np.abs(err_after))),
    }


def apply_calibration(spectrum: dict, ML1: float, ML2: float, ML3: float = 0.0):
    """
    Return a copy of `spectrum` with the calibration coefficients replaced and
    'cent_mzs' recomputed from 'cent_freqs'. The frequency axes are the
    measurement and are left untouched, and the profile m/z axis is derived on
    demand by get_raw_mzs(), so nothing else needs updating.

    The coefficients the file was acquired with are kept under 'ML1_acq',
    'ML2_acq' and 'ML3_acq', written only the first time, so a spectrum can be
    re-calibrated repeatedly without losing them.
    """
    new = dict(spectrum)
    for key in ('ML1', 'ML2', 'ML3'):
        new.setdefault(key + '_acq', spectrum[key])
    new['ML1'], new['ML2'], new['ML3'] = float(ML1), float(ML2), float(ML3)
    if 'cent_freqs' in spectrum:
        new['cent_mzs'] = mz_from_frequency(spectrum['cent_freqs'], ML1, ML2, ML3)
    return new


def recalibrate(spectrum: dict, mz_ref, tol_ppm: float = 1.0, mode: str = 'auto',
                selection=None, min_intensity: float = None,
                min_rel_intensity: float = 0.0):
    """
    Re-calibrate a centroided spectrum against a set of exactly known masses.

    Candidates are listed by match_calibrants, one is chosen per reference mass
    by select_calibrants (lowest absolute error unless `selection` says
    otherwise), ML1 and optionally ML2 are re-fitted in the frequency domain,
    and the centroid m/z axis is recomputed. The profile axis follows
    automatically, since get_raw_mzs() derives it from 'freqs' and the
    coefficients. ML3 is passed through unchanged.

    - tol_ppm   : matching tolerance, 1 ppm by default.
    - selection : None, a dict {calibrant_index: candidate_position}, or a
                  sequence of positions, one per reference mass.
    - mode      : passed to fit_calibration.

    """
    matched = match_calibrants(spectrum, mz_ref, tol_ppm=tol_ppm,
                               min_intensity=min_intensity,
                               min_rel_intensity=min_rel_intensity)
    chosen = select_calibrants(matched, selection=selection)
    if chosen['mz_ref'].size == 0:
        raise ValueError(
            f"No centroid lies within {tol_ppm:g} ppm of any reference mass. "
            "Either the calibrants are absent from this spectrum or the "
            "calibration is further out than the tolerance allows.")

    ML1_0 = float(spectrum['ML1'])
    ML2_0 = float(spectrum['ML2'])
    ML3_0 = float(spectrum['ML3'])
    fit = fit_calibration(chosen['f_obs'], chosen['mz_ref'], ML1_0, ML2_0, ML3_0,
                          mode=mode)

    new = apply_calibration(spectrum, fit['ML1'], fit['ML2'], fit['ML3'])
    new['recalibration'] = {
        'mode': fit['mode'],
        'n_ref': fit['n_ref'],
        'ML1_before': ML1_0, 'ML2_before': ML2_0, 'ML3_before': ML3_0,
        'mz_ref': chosen['mz_ref'],
        'f_obs': chosen['f_obs'],
        'mz_obs_before': chosen['mz_obs'],
        'mz_obs_after': mz_from_frequency(chosen['f_obs'], fit['ML1'],
                                          fit['ML2'], fit['ML3']),
        'intensity': chosen['intensity'],
        'fwhm': chosen['fwhm'],
        'fwhm_unit': matched['fwhm_unit'],
        'centroid_index': chosen['index'],
        'position_used': chosen['position'],
        'n_candidates': matched['n_candidates'],
        'candidates': matched['candidates'],
        'error_ppm_before': fit['error_ppm_before'],
        'error_ppm_after': fit['error_ppm_after'],
        'rms_ppm_before': fit['rms_ppm_before'],
        'rms_ppm_after': fit['rms_ppm_after'],
        'max_abs_ppm_after': fit['max_abs_ppm_after'],
        'unmatched': chosen['unmatched'],
        'tol_ppm': float(tol_ppm),
        'selection': selection,
    }
    return new


def calibration_report(spectrum: dict):
    """
    Text summary of a re-calibrated spectrum, listing the calibrants used and
    every other candidate that fell inside the tolerance, with the position
    number needed to select it instead.
    """
    r = spectrum['recalibration'] if 'recalibration' in spectrum else spectrum
    unit = r.get('fwhm_unit')
    w_label = 'FWHM(ppm)' if unit == 'relative' else ('FWHM(Da)' if unit else 'FWHM')
    lines = [
        f"mode: {r['mode']}   calibrants used: {r['n_ref']}   "
        f"tolerance: {r['tol_ppm']:g} ppm",
        f"ML1: {r['ML1_before']:.12g} -> {spectrum.get('ML1', float('nan')):.12g}",
        f"ML2: {r['ML2_before']:.12g} -> {spectrum.get('ML2', float('nan')):.12g}",
        f"ML3: {r['ML3_before']:.12g} (not fitted)",
        f"RMS error: {r['rms_ppm_before']:.4f} -> {r['rms_ppm_after']:.4f} ppm"
        f"   (max |err| {r['max_abs_ppm_after']:.4f} ppm)",
    ]
    if r.get('unmatched'):
        lines.append("no candidate within tolerance: "
                     + ", ".join(f"{m:.6f}" for m in r['unmatched']))
    lines.append("")
    lines.append(f"{'m/z ref':>13} {'m/z before':>13} {'m/z after':>13} "
                 f"{'before(ppm)':>12} {'after(ppm)':>11} {'pos':>4}")
    for mzr, mb, ma, eb, ea, p in zip(r['mz_ref'], r['mz_obs_before'], r['mz_obs_after'],
                                      r['error_ppm_before'], r['error_ppm_after'],
                                      r['position_used']):
        lines.append(f"{mzr:13.6f} {mb:13.6f} {ma:13.6f} {eb:12.4f} {ea:11.4f} {p:4d}")

    extra = [(i, c) for i, c in enumerate(r.get('candidates', [])) if c['index'].size > 1]
    if extra:
        lines.append("")
        lines.append("More than one centroid inside the tolerance; pass "
                     "selection={calibrant: position} to choose another:")
        lines.append(f"  {'calibrant':>9} {'pos':>4} {'m/z':>13} {'error(ppm)':>11} "
                     f"{'intensity':>12} {w_label:>10}")
        for i, c in extra:
            for p in range(c['index'].size):
                lines.append(f"  {i:9d} {p:4d} {c['mz'][p]:13.6f} {c['error_ppm'][p]:11.4f} "
                             f"{c['intensity'][p]:12.4g} {c['fwhm'][p]:10.4g}")
    return "\n".join(lines)


### Spectrum filtering

def filter_spectrum(spectrum: dict, mz_range: tuple = None):
    """
    Filter the spectrum by m/z range.

    spectrum: dictionary from previous processing steps.
    mz_range: tuple (min_mz, max_mz) to filter the spectrum. If None, no filtering is applied.

    The profile and centroid arrays are each cut with a single mask built on
    their frequency axis, so the arrays of a given set always keep the same
    length. Every other entry of the dictionary is carried over unchanged.
    """
    if mz_range is None:
        return spectrum

    min_mz, max_mz = mz_range
    min_mz_freq = frequency_from_mz(min_mz, spectrum['ML1'], spectrum['ML2'], spectrum['ML3'])
    max_mz_freq = frequency_from_mz(max_mz, spectrum['ML1'], spectrum['ML2'], spectrum['ML3'])

    # Note: frequencies decrease as m/z increases
    freq_mask = (spectrum['freqs'] >= max_mz_freq) & (spectrum['freqs'] <= min_mz_freq)

    filtered_spectrum = dict(spectrum)
    filtered_spectrum['freqs'] = spectrum['freqs'][freq_mask]
    filtered_spectrum['raw_ints'] = spectrum['raw_ints'][freq_mask]
    if 'mag_ints' in spectrum:          # absorption spectra also carry the magnitude profile
        filtered_spectrum['mag_ints'] = spectrum['mag_ints'][freq_mask]

    if 'cent_freqs' in spectrum:        # profile-only spectra have no centroid arrays yet
        cent_freq_mask = (spectrum['cent_freqs'] >= max_mz_freq) & (spectrum['cent_freqs'] <= min_mz_freq)
        filtered_spectrum['cent_mzs'] = spectrum['cent_mzs'][cent_freq_mask]
        filtered_spectrum['cent_ints'] = spectrum['cent_ints'][cent_freq_mask]
        filtered_spectrum['cent_freqs'] = spectrum['cent_freqs'][cent_freq_mask]
        if spectrum.get('cent_fwhm') is not None:
            filtered_spectrum['cent_fwhm'] = spectrum['cent_fwhm'][cent_freq_mask]
        for key in ('cent_sn', 'cent_phase_anomaly'):   # extra arrays from absorption_centroiding
            if spectrum.get(key) is not None:
                filtered_spectrum[key] = spectrum[key][cent_freq_mask]

    return filtered_spectrum


### Absorption mode
#
# An absorption-mode spectrum is the real part of the complex spectrum after every point has been
# rotated back by the phase its ions had when detection started. For the stepped frequency-sweep
# (chirp) excitation used by the instrument, that phase is
#
#     Phi(f) = 2*pi*f*T + pi*(f0 - f)**2 / R + C
#
#   f0 : first frequency of the excitation sweep (ExciteSweep file)
#   R  : sweep rate in Hz/s (frequency step / step length P_3); positive for a high-to-low sweep
#   T  : time from the start of the sweep to the start of detection (fitted)
#   C  : constant phase offset (fitted)
#
# The quadratic term comes from the excitation alone. T and C are fitted from the spectrum's own
# peaks with a coherence scan: each peak's measured phase is turned into a unit vector after
# removing the model; the T that makes these vectors line up best (longest vector sum) is found
# with an FFT over all candidate T, then refined, and C is the angle of that vector sum. No 2*pi
# cycle counting is needed.



class TooFewPhasePeaks(ValueError):
    """
    Raised by absorption_spectrum when a spectrum has too few peaks to fit its phase function.
    Batch loops can catch this specific error to skip such spectra without hiding
    other errors:
        try:
            spec = fp.absorption_spectrum(path)
        except fp.TooFewPhasePeaks:
            continue
    """


def get_excitation(path_dir1):
    """
    Read the excitation sweep from a Bruker .d folder.

    The ExciteSweep file inside the method (.m) folder lists the frequency of every step of the
    sweep; P_3 in the .method file is the duration of each step in microseconds.

    Returns a dict with:
      'sweep_freqs' : the step frequencies in Hz, in the order they were broadcast
      'step_s'      : duration of each step in seconds
      'f_start', 'f_end' : first and last frequency of the sweep
      'sweep_rate'  : (f_start - f_end) / sweep duration, in Hz/s (positive for high-to-low)
      'n_steps'     : number of steps
    """
    method = [f for f in os.listdir(path_dir1) if f.endswith('.m')]
    if len(method) != 1:
        raise Exception("Path to method file is ambiguous")
    path_dir2 = os.path.join(path_dir1, method[0])

    sweep_file = os.path.join(path_dir2, 'ExciteSweep')
    if not os.path.isfile(sweep_file):
        raise FileNotFoundError(f"No ExciteSweep file in {path_dir2}; absorption mode needs the "
                                "excitation frequency list")
    sweep = []
    with open(sweep_file) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('*'):    # skip blank lines and the '****' header
                continue
            try:
                sweep.append(float(line))
            except ValueError:
                continue
    sweep = np.asarray(sweep, dtype=np.float64)
    if sweep.size < 2:
        raise ValueError(f"ExciteSweep in {path_dir2} holds fewer than two frequencies")

    m_file = [f for f in os.listdir(path_dir2) if f.endswith('.method')]
    if len(m_file) != 1:
        raise Exception("Path to method file is ambiguous")
    root = ET.parse(os.path.join(path_dir2, m_file[0])).getroot()
    step_s = np.float64(root.find("paramlist/param[@name='P_3']/value").text) * 1e-6

    # The phase model assumes equally spaced steps (a linear stepped sweep)
    steps = np.diff(sweep)
    if not np.allclose(steps, steps[0], rtol=1e-3, atol=0.05):
        raise ValueError("ExciteSweep steps are not evenly spaced; the quadratic phase model "
                         "assumes a linear frequency sweep")

    step_hz = (sweep[0] - sweep[-1]) / (sweep.size - 1)
    return {'sweep_freqs': sweep,
            'step_s': float(step_s),
            'f_start': float(sweep[0]),
            'f_end': float(sweep[-1]),
            'sweep_rate': float(step_hz / step_s),
            'n_steps': int(sweep.size)}


def _interp_complex(spec_asc: np.ndarray, u: np.ndarray):
    """
    Cubic (4-point Lagrange) interpolation of a complex spectrum at fractional indices u.
    spec_asc must be in ascending-frequency order, so that index = frequency / df.
    Used to read the phase exactly at a centroid frequency, which usually falls between points.
    """
    i0 = np.floor(u).astype(int)
    t = u - i0
    xm, x0, x1, x2 = spec_asc[i0 - 1], spec_asc[i0], spec_asc[i0 + 1], spec_asc[i0 + 2]
    return (xm * (-t * (t - 1) * (t - 2) / 6) + x0 * ((t + 1) * (t - 1) * (t - 2) / 2)
            + x1 * (-(t + 1) * t * (t - 2) / 2) + x2 * ((t + 1) * t * (t - 1) / 6))


def select_phase_peaks(mag_asc: np.ndarray, df: float, ML1: float, ML2: float, ML3: float,
                       f_lo: float, f_hi: float, snr: float = 20.0, fwhm_tol: float = 0.3):
    """
    Pick the peaks whose phases are used to fit the phase function.

    The magnitude profile between f_lo and f_hi is centroided with pyopenms_centroiding (the same
    peak picker used for magnitude-mode spectra), keeping peaks above `snr`. Overlapping peaks give
    unreliable phases, and they show up as unusually wide peaks, so peaks whose width deviates more
    than `fwhm_tol` (fractionally) from the typical width at their m/z are discarded. In FT-ICR the
    width in ppm grows linearly with m/z, so FWHM(ppm)/(m/z) is compared with its median.

    Returns the centroid frequencies (Hz), their magnitude intensities, and the number of
    centroids found before the width filter.
    """
    i_lo, i_hi = int(np.ceil(f_lo / df)), int(np.floor(f_hi / df))
    idx = np.arange(i_lo, i_hi + 1)
    # pyopenms_centroiding expects the package's convention: descending frequency, ascending m/z
    profile = {'raw_ints': mag_asc[idx][::-1].astype(np.float64),
               'freqs': (idx * df)[::-1],
               'ML1': ML1, 'ML2': ML2, 'ML3': ML3}
    cent = pyopenms_centroiding(profile, snr=snr, report_FWHM=True, report_FWHM_unit='relative',
                                sn_write_log_messages=False)
    f, ints, fwhm, mz = cent['cent_freqs'], cent['cent_ints'], cent['cent_fwhm'], cent['cent_mzs']

    # Keep away from the profile edges, where the 4-point interpolation would run out of points
    ok = (f > f_lo + 3 * df) & (f < f_hi - 3 * df)
    q = fwhm / mz
    if ok.sum() > 0:
        q_med = np.median(q[ok])
        ok &= (q > (1 - fwhm_tol) * q_med) & (q < (1 + fwhm_tol) * q_med)

    return f[ok], ints[ok], int(f.size)


def _coherence_scan(f: np.ndarray, phi: np.ndarray, w: np.ndarray, quad: np.ndarray,
                    T_max: float = 0.12, T_prior: float = None, T_window: float = 0.5e-6):
    """
    Find the delay T that best aligns the peak phases with the model quad + 2*pi*f*T + C.

    coherence(T) = | sum_i w_i * exp(i*(phi_i - quad_i - 2*pi*f_i*T)) | / sum_i w_i

    is 1 when every peak agrees with the model and close to 0 when the phases are random.
    Without T_prior, all T between 0 and T_max are scanned at once with one FFT (the sum is a
    Fourier transform of the peak list), then the best value is refined. With T_prior (e.g. the
    median T of other spectra acquired with the same method), only T_prior +/- T_window is searched,
    which avoids picking a neighbouring maximum in sparse spectra.

    Returns T (s), C (rad), the coherence at T, and the scan margin (best maximum divided by the
    best maximum outside the main peak; NaN when T_prior is used). Low margins (< ~2) mean the
    choice of T was not clear-cut.
    """
    z = w * np.exp(1j * (phi - quad))

    def score(T):
        return np.abs(np.sum(z * np.exp(-2j * np.pi * f * T)))

    margin = np.nan
    if T_prior is None:
        # Place the peaks on a 0.25 Hz grid; the FFT of that grid evaluates the sum on a grid of T
        dfq = 0.25
        L = 1 << int(np.ceil(np.log2(f.max() / dfq + 2)))
        g = np.zeros(L, complex)
        np.add.at(g, np.round(f / dfq).astype(int), z)
        S = np.abs(fft(g))
        # S is a spectrum where the x axis (which in a mass spectrum would be the frequencies and then
        # their corresponding m/z values) is all the different possible values of T considered in the sweep
        # and the y axis (the intensities, which in a mass spectrum would be a proxy for the number of ions)
        # is the Coherence score, counting the number of peaks that agree with each given value of T
        T_grid = np.arange(L) / (L * dfq)
        sel = T_grid < T_max
        S_sel = S[sel]
        j = int(np.argmax(S_sel)) # Find the highest peak in the spectrum
        far = np.abs(np.arange(S_sel.size) - j) > 10
        margin = float(S_sel[j] / S_sel[far].max()) # Purity check on the base peak
        T0, half = T_grid[j], 2.0 / (L * dfq)
    else:
        T0, half = float(T_prior), float(T_window)

    # Dense evaluation around T0, then a bounded 1-D refinement around the best point
    # Because the initial search was too coarse to find the true apex of the base peak,
    # this section re-draws the region around that peak on a much denser grid, then
    # takes the new highest point, then further refines the value with a
    # continuous search by using scipy's minimize_scalar
    T_dense = T0 + np.linspace(-half, half, 401)
    E = np.exp(-2j * np.pi * np.outer(T_dense, f))
    S_dense = np.abs(E @ z)
    k = int(np.argmax(S_dense))
    step = T_dense[1] - T_dense[0]
    T = minimize_scalar(lambda t: -score(t), bounds=(T_dense[k] - step, T_dense[k] + step),
                        method='bounded', options={'xatol': 1e-12}).x

    total = np.sum(z * np.exp(-2j * np.pi * f * T))
    return float(T), float(np.angle(total)), float(np.abs(total) / w.sum()), margin


def fit_phase_function(f: np.ndarray, phi: np.ndarray, w: np.ndarray, excitation: dict,
                       T_prior: float = None, T_window: float = 0.5e-6, T_max: float = 0.12):
    """
    Fit the phase function Phi(f) to measured peak phases with the coherence scan (see section
    header).

    - f, phi, w   : peak frequencies (Hz), measured phases (rad, wrapped) and weights
    - excitation  : output of get_excitation
    - T_prior, T_window : optional narrow search for T (see _coherence_scan)
    - T_max       : upper end of the T scan (s)

    The phase function is stored as a quadratic in x = (f - center_hz) / scale_hz:
    Phi(f) = c0 + c1*x + c2*x**2   (coefs = [c0, c1, c2]), the model above written out.
    Use phase_function(fit, freqs) to evaluate it.

    Returns a dict with the fit, quality measures and per-peak values:
      'T', 'C', 'coherence', 'margin' : coherence-scan results
      'coefs', 'center_hz', 'scale_hz' : the phase function
      'median_res_deg', 'frac_within_20deg' : phase residuals over all peaks used
      'weighted_median_res_deg' : median |residual| weighted like the fit (sqrt intensity);
                        the better summary when artefact peaks outnumber real ions
      'peak_freqs', 'peak_res_deg', 'peak_weights' : per-peak values for quality control
    """
    f0, R = excitation['f_start'], excitation['sweep_rate']
    quad = np.pi * (f0 - f) ** 2 / R

    T, C, coh, margin = _coherence_scan(f, phi, w, quad, T_max=T_max, T_prior=T_prior,
                                        T_window=T_window)

    # Same model written as a quadratic in x = (f - fc)/s
    fc, s = float(f.mean()), 1e5
    d = f0 - fc
    coefs = np.array([np.pi * d ** 2 / R + 2 * np.pi * T * fc + C,
                      -2 * np.pi * s * d / R + 2 * np.pi * T * s,
                      np.pi * s ** 2 / R])
    pred = np.polynomial.polynomial.polyval((f - fc) / s, coefs)
    res = np.angle(np.exp(1j * (phi - pred)))

    # Weighted median of |residual|: in spectra with few real ions (e.g. calibrants), weak artefact
    # peaks (harmonics, satellites) can dominate the plain median although the ions are well phased
    order = np.argsort(np.abs(res))
    cw = np.cumsum(w[order])
    wmed = np.abs(res)[order][np.searchsorted(cw, 0.5 * cw[-1])]

    return {'T': T, 'C': C, 'coherence': coh, 'margin': margin, 'T_prior': T_prior,
            'coefs': coefs, 'center_hz': fc, 'scale_hz': s,
            'n_peaks': int(f.size),
            'median_res_deg': float(np.degrees(np.median(np.abs(res)))),
            'weighted_median_res_deg': float(np.degrees(wmed)),
            'frac_within_20deg': float(np.mean(np.abs(res) < np.deg2rad(20))),
            'peak_freqs': f, 'peak_res_deg': np.degrees(res), 'peak_weights': w}


def phase_function(fit: dict, freqs):
    """Evaluate a fitted phase function (output of fit_phase_function) at the given frequencies."""
    x = (np.asarray(freqs, dtype=np.float64) - fit['center_hz']) / fit['scale_hz']
    return np.polynomial.polynomial.polyval(x, fit['coefs'])


def _same_window(a: dict, b: dict) -> bool:
    """True if two apodize() keyword sets give the same window (aliases resolved)."""
    def norm(k):
        k = {'F': 0.5, 'beta': np.pi, 'tukey_alpha': 0.1, 'std_frac': 0.15, **k}
        f = k['function'].strip().lower().replace("_", "-")
        f = _ALIASES.get(f, f)
        shape = {'kaiser': k['beta'], 'tukey': k['tukey_alpha'], 'gaussian': k['std_frac']}.get(f)
        return f, (None if f == 'none' else float(k['F'])), shape      # F does nothing to a boxcar
    return norm(a) == norm(b)


def _window_start(function: str = "kilgour", F: float = 0.25, beta: float = np.pi,
                  tukey_alpha: float = 0.1, std_frac: float = 0.15, n: int = 4096):
    """Value of an apodization window at the first point of the transient, relative to its maximum."""
    w = apodize(np.ones(n), function=function, F=F, beta=beta, tukey_alpha=tukey_alpha, std_frac=std_frac)
    return float(w[0] / w.max())


def absorption_lobe_fraction(function: str = "kilgour", F: float = 0.25, beta: float = np.pi,
                             tukey_alpha: float = 0.1, std_frac: float = 0.15, n: int = 4096):
    """
    Depth of the deepest negative side lobe of an absorption-mode peak, relative to the peak
    height, for a given apodization window: -min/max of the real part of the window's Fourier
    transform. This ignores the decay of the transient, which makes real lobes slightly
    shallower; for kilgour it gives 0.55 (F=0.5), 0.34 (F=0.25) and 0.16 (F=0.1), against
    measured values of about 0.53, 0.35 and 0.17.
    """
    w = apodize(np.ones(n), function=function, F=F, beta=beta, tukey_alpha=tukey_alpha, std_frac=std_frac)
    a = np.real(fft(w, 64 * n))
    return float(-a.min() / a.max())


def absorption_spectrum(path_dir: str, apodization_function: str = "kilgour", F: float = 0.25,
                        beta: float = np.pi, tukey_alpha: float = 0.1, std_frac: float = 0.15,
                        zp_factor: int = 4, mz_range: tuple = None,
                        phase_snr: float = 20.0, fwhm_tol: float = 0.3, band_margin_hz: float = 2000.0,
                        T_prior: float = None, T_window: float = 0.5e-6):
    """
    Build an absorption-mode spectrum as a dictionary from a Bruker .d file.
    Mirrors magnitude_spectrum: 'raw_ints' holds the absorption-mode profile, so the downstream
    functions work on the same keys. The magnitude profile is kept under 'mag_ints'.

    - apodization_function, F, beta, tukey_alpha, std_frac : the apodization, as in
                    magnitude_spectrum (see apodize). Every window accepted there is accepted here.
                    The default, 'kilgour' (a Hann window whose maximum is moved to F; Kilgour and
                    Van Orden 2015), is the recommended window for absorption mode. F trades
                    resolution for negative side lobes next to each peak; measured against
                    sine-window magnitude spectra: F=0.5 -> 2.5x narrower peaks, lobes ~-53% of the
                    peak height; F=0.25 (default) -> 2.0x, ~-35%; F=0.1 -> 1.7x, ~-17%.
                    Windows that are not zero at the start of the transient (e.g. 'none'/boxcar,
                    'hamming', or any window with F=0) give each strong peak a broad negative
                    offset and ringing out to a few hundred Hz (Baseline_Check.ipynb); a warning is
                    issued for them.
                    The phase function is fitted on the spectrum made with the chosen window, so
                    the window applies to both the phase fit and the absorption spectrum. Only the
                    default (kilgour F=0.25) has been validated for the phase fit. Known problems
                    with other windows: with boxcar ('none'), the sinc side lobes (phase flipped by
                    180 deg) are picked as phase peaks and the fit fails (T off by tens of ms);
                    windows with their maximum mid-transient (e.g. kilgour F=0.5) split
                    fast-dephasing low-m/z ions into +-90 deg centroid pairs, which degrades the fit.
                    A warning is issued if the median phase residual exceeds 15 deg (benchmark: 1.7-6.3
                    deg for kilgour F=0.1-0.5 and sine; 45-69 deg for boxcar, where the fit fails;
                    absorption_benchmark/phase_window_check.csv). Check phase_report after changing
                    the window. To fit the phase with one window
                    and build the spectrum with another, use the lower-level functions
                    (select_phase_peaks, fit_phase_function, phase_function) directly.
                    The depth of the side lobes of the chosen window is stored under
                    'lobe_fraction' (used by absorption_centroiding).
    - zp_factor   : zero-padding factor.
    - mz_range    : (min_mz, max_mz) to keep, as in magnitude_spectrum.
    - phase_snr   : S/N threshold for the peaks used to fit the phase (higher = fewer, more
                    reliable peaks). This is separate from the S/N used later for centroiding.
    - fwhm_tol    : width filter for the phase peaks (see select_phase_peaks).
    - band_margin_hz : peaks closer than this to the ends of the excitation sweep are not used.
    - T_prior, T_window : optional narrow search for the detection delay T, e.g. the median T of
                    other spectra acquired with the same method (see _coherence_scan).

    The phase function is only meaningful inside the excitation band (between the first and last
    sweep frequencies); outside it there are no excited ions and the values are extrapolated.
    """
    data = get_data(path_dir)
    excitation = get_excitation(path_dir)
    ML1, ML2, ML3, sw_h = data['ML1'], data['ML2'], data['ML3'], data['SW_h']

    # Apodization and complex spectrum
    window_kw = dict(function=apodization_function, F=F, beta=beta, tukey_alpha=tukey_alpha,
                     std_frac=std_frac)
    w0 = _window_start(**window_kw)
    if w0 > 0.01:
        name = f"{apodization_function!r} window" + ("" if _same_window(window_kw, {'function': 'none'}) else f" (F={F})")
        warnings.warn(f"The {name} is {w0:.2f} of its maximum at the "
                      "start of the transient: expect a broad negative baseline offset and ringing "
                      "around strong peaks in the absorption spectrum, and its side lobes can be "
                      "picked as phase peaks and spoil the phase fit (check phase_report). "
                      "A window that is zero at t = 0, such as the default kilgour F=0.25, avoids both.",
                      stacklevel=2)
    spec = fid_to_complex(apodize(data['FID'], **window_kw), zp_factor=zp_factor)   # descending frequency
    freqs = calculate_frequencies(spec, sw_h)
    df = sw_h / spec.size

    spec_asc = spec[::-1]                                         # ascending: index = f / df

    # Peaks used to measure the phase: inside the excitation band and below the Nyquist frequency
    f_lo = min(excitation['f_start'], excitation['f_end']) + band_margin_hz
    f_hi = min(max(excitation['f_start'], excitation['f_end']), sw_h) - band_margin_hz
    peak_f, peak_int, n_cent = select_phase_peaks(np.abs(spec_asc), df, ML1, ML2, ML3,
                                                  f_lo, f_hi, snr=phase_snr, fwhm_tol=fwhm_tol)
    if peak_f.size < 20:
        raise TooFewPhasePeaks(f"Only {peak_f.size} peaks available to fit the phase "
                               f"(phase_snr={phase_snr}, minimum 20) in {path_dir}")
    peak_phi = np.angle(_interp_complex(spec_asc, peak_f / df))

    # Fit the phase function and rotate the whole spectrum
    fit = fit_phase_function(peak_f, peak_phi, np.sqrt(peak_int), excitation, T_prior=T_prior,
                             T_window=T_window)
    fit['n_centroids_before_width_filter'] = n_cent
    if fit['median_res_deg'] > 15.0:
        # Benchmark spectra: 1.7-6.3 deg for kilgour (F 0.1-0.5) and sine windows, 45-69 deg when the
        # fit fails (boxcar). A failed fit gives a meaningless absorption spectrum.
        warnings.warn(f"Phase fit looks unreliable for {path_dir}: median phase residual "
                      f"{fit['median_res_deg']:.1f} deg (well-phased spectra: below ~7 deg). "
                      f"Check phase_report; the apodization window ({apodization_function!r}, F={F}) "
                      "is the most likely cause.", stacklevel=2)
    absorption =np.real(spec * np.exp(-1j * phase_function(fit, freqs)))
    magnitude = np.abs(spec)

    # Trim to mz_range, as in magnitude_spectrum
    keep, f_bounds = _mz_range_mask(freqs, mz_range, ML1, ML2, ML3, sw_h)

    spectrum = {'raw_ints': absorption[keep],
                'mag_ints': magnitude[keep],
                'freqs': freqs[keep],
                'mode': 'absorption',
                'ML1': ML1,
                'ML2': ML2,
                'ML3': ML3,
                'apodization_function': apodization_function,
                'F': F,
                'beta': beta,
                'tukey_alpha': tukey_alpha,
                'std_frac': std_frac,
                'lobe_fraction': absorption_lobe_fraction(**window_kw),
                'zp_factor': zp_factor,
                'mz_range': mz_range,
                'f_range': f_bounds,
                'SW_h': sw_h,
                'excitation': {k: v for k, v in excitation.items() if k != 'sweep_freqs'},
                'phase_fit': fit,
                'phase_params': {'phase_snr': phase_snr, 'fwhm_tol': fwhm_tol,
                                 'band_margin_hz': band_margin_hz, 'T_prior': T_prior,
                                 'T_window': T_window}}

    return spectrum


def phase_report(spectrum: dict):
    """Text summary of the phase fit of an absorption-mode spectrum."""
    p = spectrum['phase_fit']
    e = spectrum['excitation']
    mz = mz_from_frequency(p['peak_freqs'], spectrum['ML1'], spectrum['ML2'], spectrum['ML3'])
    res = np.abs(p['peak_res_deg'])
    lines = [
        f"apodization (spectrum and phase fit): {spectrum.get('apodization_function', '?')}, "
        f"F = {spectrum.get('F', '?')}",
        f"excitation: {e['n_steps']} steps of {e['step_s'] * 1e6:g} us, "
        f"{e['f_start']:.0f} -> {e['f_end']:.0f} Hz ({e['sweep_rate'] / 1e6:.3f} Hz/us)",
        f"T = {p['T'] * 1e3:.6f} ms   C = {p['C']:.3f} rad   coherence = {p['coherence']:.3f}   "
        f"scan margin = {p['margin']:.2f}" + (f"   (T_prior {p['T_prior'] * 1e3:.6f} ms)"
                                               if p['T_prior'] is not None else ""),
        f"peaks used: {p['n_peaks']} (of {p.get('n_centroids_before_width_filter', '?')} centroids)",
        f"phase residual: median {p['median_res_deg']:.2f} deg, "
        f"intensity-weighted median {p['weighted_median_res_deg']:.2f} deg, "
        f"{100 * p['frac_within_20deg']:.0f}% within 20 deg",
        "median |residual| by m/z:",
    ]
    for lo, hi in [(0, 200), (200, 400), (400, 700), (700, np.inf)]:
        s = (mz >= lo) & (mz < hi)
        if s.any():
            lines.append(f"  m/z {lo:>4}-{hi:<5}: n={s.sum():5d}  {np.median(res[s]):6.2f} deg")
    return "\n".join(lines)


### Absorption-mode centroiding
#
# pyopenms_centroiding cannot be used on absorption profiles as it is:
#   - its noise estimate is the median intensity in a window, which is close to zero for absorption
#     data (the noise is centred on zero), so its S/N filter lets almost everything through;
#   - with negative intensities and the S/N filter switched off it can hang.
# absorption_centroiding therefore uses PeakPickerHiRes only to locate peaks (on the profile with
# negative values set to zero, S/N filter off) and computes the S/N itself from the absorption noise.
#
# S/N definition: height / (1.1774 * sigma), with sigma a robust (MAD) estimate of the absorption
# noise. For pure noise, the median of a magnitude spectrum is 1.1774 * sigma (Rayleigh
# distribution), so this S/N is on the same scale as the median-based S/N of magnitude spectra, and
# the same threshold (e.g. 3.3) means the same thing in both modes.

_RAYLEIGH_MEDIAN = np.sqrt(2.0 * np.log(2.0))   # 1.1774


def _local_noise_sigma(profile: np.ndarray, freqs: np.ndarray, f_query: np.ndarray, window_pts: int):
    """
    Robust noise level (1.4826 * median absolute deviation) of an absorption profile, computed in
    consecutive windows of window_pts points and interpolated at the query frequencies.
    Peaks are a small fraction of the points in a window, so they barely affect the estimate.
    """
    n_win = max(profile.size // window_pts, 1)
    edges = np.linspace(0, profile.size, n_win + 1).astype(int)
    sig, centers = np.empty(n_win), np.empty(n_win)
    for k in range(n_win):
        seg = profile[edges[k]:edges[k + 1]]
        sig[k] = 1.4826 * np.median(np.abs(seg - np.median(seg)))
        centers[k] = freqs[(edges[k] + edges[k + 1]) // 2]
    o = np.argsort(centers)
    return np.interp(f_query, centers[o], sig[o])


def _ppm_to_nearest(mz_query: np.ndarray, mz_sorted: np.ndarray):
    """ppm distance from each query m/z to the nearest value of a sorted array, and its index."""
    if mz_sorted.size == 0:
        return np.full(mz_query.size, np.inf), np.zeros(mz_query.size, dtype=int)
    i = np.clip(np.searchsorted(mz_sorted, mz_query), 1, max(mz_sorted.size - 1, 1))
    left = mz_sorted[i - 1]
    right = mz_sorted[np.minimum(i, mz_sorted.size - 1)]
    j = np.where(np.abs(mz_query - left) <= np.abs(mz_query - right), i - 1, np.minimum(i, mz_sorted.size - 1))
    return (mz_query - mz_sorted[j]) / mz_query * 1e6, j


def absorption_centroiding(spectrum: dict, snr: float = 3.3, noise_window_pts: int = 32768,
                           anomaly_snr: float = 10.0, match_ppm: float = 1.0,
                           shoulder_fwhm: float = 3.0, lobe_fraction: float = None, **picker_kwargs):
    """
    Centroid an absorption-mode spectrum (output of absorption_spectrum).

    - snr            : S/N threshold, on the same scale as magnitude-mode S/N (see section header).
    - noise_window_pts : number of profile points per noise-estimation window.
    - anomaly_snr, match_ppm, shoulder_fwhm : settings for the phase-anomaly check (below).
    - lobe_fraction  : depth of the negative side lobes relative to the peak; only used for the
                       noise-share estimate. None (default) takes the value absorption_spectrum
                       computed for the spectrum's apodization window (0.34 for kilgour F=0.25).
    - picker_kwargs  : other PeakPickerHiRes settings passed to pyopenms_centroiding
                       (e.g. spd, spacing_difference_gap, missing). The S/N filter is always off.

    Phase anomalies: a few ions come out far out of phase (e.g. very abundant ions, probably
    because of space charge) and appear as negative peaks in absorption mode, so they would be
    missing from the centroid list. Magnitude peaks (from the magnitude profile of the same
    spectrum) with S/N >= anomaly_snr are added to the list, using their magnitude-mode centroid,
    when
      - no absorption centroid lies within match_ppm of them,
      - the absorption profile is negative at their position (phase error > 90 deg), and
      - they are not a shoulder of a bigger magnitude peak (no bigger peak within shoulder_fwhm of
        that peak's FWHM); such shoulders are magnitude-mode artefacts, not separate ions.
    These entries are marked True in 'cent_phase_anomaly'.

    Returns a copy of the spectrum with the same centroid keys as pyopenms_centroiding
    ('cent_mzs', 'cent_ints', 'cent_freqs', 'cent_fwhm' in ppm), plus
      'cent_sn'            : S/N of every centroid
      'cent_phase_anomaly' : True for the magnitude-derived entries described above
      'centroiding'        : the settings used
      'centroid_qc'        : estimated share of noise peaks per S/N band, and the anomaly list.

    Noise-share estimate: absorption noise is symmetric around zero, so the number of negative
    noise spikes beyond the threshold estimates the number of positive noise peaks. Negative
    excursions near peaks (side lobes) are excluded; baseline roll and badly phased peaks still add
    some, so the estimate is an upper bound.
    """
    if spectrum.get('mode') != 'absorption' or 'mag_ints' not in spectrum:
        raise ValueError("absorption_centroiding needs a spectrum from absorption_spectrum")
    if 'snr' in picker_kwargs:
        raise ValueError("pass the S/N threshold as snr=..., not through picker_kwargs")

    if lobe_fraction is None:
        lobe_fraction = spectrum.get('lobe_fraction')
    if lobe_fraction is None:                       # spectrum made before 'lobe_fraction' was stored
        lobe_fraction = absorption_lobe_fraction(spectrum.get('apodization_function', 'kilgour'),
                                                 spectrum.get('F', 0.25), spectrum.get('beta', np.pi),
                                                 spectrum.get('tukey_alpha', 0.1),
                                                 spectrum.get('std_frac', 0.15))

    A, M, freqs = spectrum['raw_ints'], spectrum['mag_ints'], spectrum['freqs']
    ML1, ML2, ML3 = spectrum['ML1'], spectrum['ML2'], spectrum['ML3']

    def locate(ints):
        prof = {'raw_ints': np.clip(ints, 0, None), 'freqs': freqs, 'ML1': ML1, 'ML2': ML2, 'ML3': ML3}
        return pyopenms_centroiding(prof, snr=0.0, report_FWHM=True, report_FWHM_unit='relative',
                                    sn_write_log_messages=False, **picker_kwargs)

    # 1. All positive peaks, and their S/N from the absorption noise
    pos = locate(A)
    sn = pos['cent_ints'] / (_RAYLEIGH_MEDIAN *
                             _local_noise_sigma(A, freqs, pos['cent_freqs'], noise_window_pts))
    keep = sn >= snr
    mzs, ints, fqs, fwhm, sn = (pos['cent_mzs'][keep], pos['cent_ints'][keep], pos['cent_freqs'][keep],
                                pos['cent_fwhm'][keep], sn[keep])

    # 2. Noise-share estimate from the negative side, away from the side lobes of real peaks
    neg = locate(-A) # positives become negative and negatives become positive, so locate keeps
                     # keeps only the negatives, since they are now positive
    sn_neg = neg['cent_ints'] / (_RAYLEIGH_MEDIAN *
                                 _local_noise_sigma(A, freqs, neg['cent_freqs'], noise_window_pts))
    lobe_src = sn >= snr / lobe_fraction            # peaks whose lobes can reach -snr
    src_mz, src_fw = mzs[lobe_src], fwhm[lobe_src]
    def near_lobe(mzq):
        """True if another lobe-source peak lies within 8 of its FWHM (a peak is not near itself)."""
        if src_mz.size == 0:
            return np.zeros(mzq.size, bool)
        i = np.searchsorted(src_mz, mzq)
        near = np.zeros(mzq.size, bool)
        for off in (-2, -1, 0, 1):                  # the closest neighbours on both sides
            j = np.clip(i + off, 0, src_mz.size - 1)
            d = np.abs(mzq - src_mz[j]) / mzq * 1e6
            near |= (d < 8 * src_fw[j]) & (d > 0)
        return near
    pos_iso = sn[~near_lobe(mzs)]
    neg_sel = sn_neg >= snr
    neg_iso = sn_neg[neg_sel][~near_lobe(neg['cent_mzs'][neg_sel])]
    bands = [(snr, 5.0), (5.0, 10.0), (10.0, np.inf)] if snr < 5 else [(snr, 10.0), (10.0, np.inf)]
    noise_share = []
    for lo, hi in bands:
        n_p = int(np.sum((pos_iso >= lo) & (pos_iso < hi)))
        n_n = int(np.sum((neg_iso >= lo) & (neg_iso < hi)))
        noise_share.append({'sn_from': lo, 'sn_to': hi, 'n_peaks': n_p, 'n_negative_spikes': n_n,
                            'est_noise_share': n_n / n_p if n_p else np.nan})

    # 3. Phase anomalies: strong magnitude peaks that are negative in absorption and not shoulders
    mag = pyopenms_centroiding({'raw_ints': M, 'freqs': freqs, 'ML1': ML1, 'ML2': ML2, 'ML3': ML3},
                               snr=float(anomaly_snr), report_FWHM=True, report_FWHM_unit='relative',
                               sn_write_log_messages=False, **picker_kwargs)
    m_mz, m_int, m_f, m_fw = mag['cent_mzs'], mag['cent_ints'], mag['cent_freqs'], mag['cent_fwhm']
    d_match, _ = _ppm_to_nearest(m_mz, mzs)
    df = freqs[0] - freqs[1]
    idx = np.clip(np.round((freqs[0] - m_f) / df).astype(int), 0, A.size - 1)
    ratio = A[idx] / np.maximum(M[idx], np.finfo(float).tiny)
    shoulder = np.zeros(m_mz.size, bool)
    for k in np.flatnonzero((np.abs(d_match) >= match_ppm) & (ratio < 0)):
        dist = np.abs(m_mz - m_mz[k]) / m_mz[k] * 1e6
        bigger = (m_int > m_int[k]) & (dist < shoulder_fwhm * m_fw)
        shoulder[k] = bigger.any()
    anom = (np.abs(d_match) >= match_ppm) & (ratio < 0) & ~shoulder
    a_sn = M[idx[anom]] / (_RAYLEIGH_MEDIAN *
                           _local_noise_sigma(A, freqs, m_f[anom], noise_window_pts))

    # 4. Merge, sorted by m/z like pyopenms output
    all_mz = np.concatenate([mzs, m_mz[anom]])
    o = np.argsort(all_mz)
    out = dict(spectrum)
    out.update({
        'cent_mzs': all_mz[o],
        'cent_ints': np.concatenate([ints, m_int[anom]])[o],
        'cent_freqs': np.concatenate([fqs, m_f[anom]])[o],
        'cent_fwhm': np.concatenate([fwhm, m_fw[anom]])[o],
        'cent_sn': np.concatenate([sn, a_sn])[o],
        'cent_phase_anomaly': np.concatenate([np.zeros(mzs.size, bool), np.ones(int(anom.sum()), bool)])[o],
        'snr': snr,
        'report_FWHM': True,
        'report_FWHM_unit': 'relative',
        'centroiding': {'method': 'absorption_centroiding', 'snr': snr,
                        'noise_window_pts': noise_window_pts, 'anomaly_snr': anomaly_snr,
                        'match_ppm': match_ppm, 'shoulder_fwhm': shoulder_fwhm,
                        'lobe_fraction': lobe_fraction, 'picker_kwargs': picker_kwargs},
        'centroid_qc': {
            'noise_share': noise_share,
            'n_absorption_centroids': int(mzs.size),
            'n_phase_anomalies': int(anom.sum()),
            'anomaly_mzs': m_mz[anom],
            'anomaly_phase_error_deg': np.degrees(np.arccos(np.clip(ratio[anom], -1, 1))),
            'n_magnitude_shoulders_skipped': int(shoulder.sum()),
        },
    })
    return out


def centroid_report(spectrum: dict):
    """Text summary of absorption_centroiding results."""
    q = spectrum['centroid_qc']
    lines = [f"centroids: {q['n_absorption_centroids']} absorption + {q['n_phase_anomalies']} phase "
             f"anomalies (magnitude-derived); {q['n_magnitude_shoulders_skipped']} magnitude shoulders "
             f"not added",
             "estimated noise share among isolated peaks (upper bound):"]
    for b in q['noise_share']:
        lines.append(f"  S/N {b['sn_from']:>4g}-{b['sn_to']:<4g}: {b['n_peaks']:6d} peaks, "
                     f"{b['n_negative_spikes']:6d} negative spikes -> ~{100 * b['est_noise_share']:.0f}% noise")
    if q['n_phase_anomalies']:
        o = np.argsort(q['anomaly_mzs'])
        shown = ", ".join(f"{m:.4f} ({e:.0f} deg)" for m, e in
                          zip(q['anomaly_mzs'][o][:15], q['anomaly_phase_error_deg'][o][:15]))
        lines.append(f"phase anomalies (m/z, phase error): {shown}"
                     + (" ..." if q['n_phase_anomalies'] > 15 else ""))
    return "\n".join(lines)
