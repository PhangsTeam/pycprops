import warnings
from astrodendro import Dendrogram, Structure, ppv_catalog
from spectral_cube import SpectralCube
from skimage.segmentation import watershed, random_walker, relabel_sequential
from skimage.morphology import disk
from astropy.io import fits
import astropy.units as u
import numpy as np
import astrodendro.pruning as pruning
import scipy.ndimage as nd
np.seterr(all='ignore')
#Shut up, I know what I'm doing
warnings.simplefilter("ignore")


def get_leaves(struct):
    if type(struct) is Dendrogram:
        return(struct.leaves)
    if type(struct) is Structure:
        return([desc for desc in struct.descendants if desc.is_leaf])

def tuples_to_arrays(peaks):
    x0 = []
    x1 = []
    x2 = []
    for peak in peaks:
        x0 += [peak[0]]
        x1 += [peak[1]]
        x2 += [peak[2]]
    x0 = np.asarray(x0)
    x1 = np.asarray(x1)
    x2 = np.asarray(x2)
    return((x0, x1, x2))


def alllocmax(cube, friends=1, specfriends=1):
    data = np.nan_to_num(cube.filled_data[:].value)
    struct = disk(friends)
    maxfilt = nd.maximum_filter(data, footprint=struct[np.newaxis, :])
    struct = np.ones((2 * specfriends + 1, 1, 1), dtype=bool)
    maxfilt = nd.maximum_filter(maxfilt, footprint=struct)
    lmaxes = np.where((data == maxfilt) * (data != 0))
    return(lmaxes)


def fellwalker(data, peaks, connectivity=1, noise_threshold=0.0, lookahead_depth=3):
    """Associate pixels with local maxima via steepest ascent paths.

    Follows the path of steepest ascent from each pixel to assign it to
    the local maximum it reaches. Noise-tolerant with look-ahead.
    Based on Kerton & Brunt (2014).

    Parameters
    ----------
    data : ndarray
        The data cube to segment.
    peaks : tuple of ndarrays
        Indices of peak positions. For 3D: (v, y, x), for 2D: (y, x).
    connectivity : int, optional
        Connectivity for neighbors. 1 for face neighbors, 2 for all neighbors.
    noise_threshold : float, optional
        Tolerance for small dips in the ascent path. Allows moving to a neighbor
        with value down to (current_val - noise_threshold). Default 0.0 (strict).
    lookahead_depth : int, optional
        Depth of look-ahead search when stuck at a local minimum. Searches up
        to this many steps ahead to find higher peaks. Default 3.

    Returns
    -------
    labels : ndarray
        Label array with each pixel assigned to a peak.
    """
    labels = np.zeros(data.shape, dtype=int)
    data_clean = np.nan_to_num(data)

    # Compute reference level for noise threshold
    data_range = np.max(data_clean) - np.min(data_clean[data_clean > 0])
    if data_range > 0 and noise_threshold > 0 and noise_threshold < 1:
        # If noise_threshold is given as a fraction (0-1), convert to absolute
        if noise_threshold < 1:
            noise_threshold_abs = noise_threshold * data_range
        else:
            noise_threshold_abs = noise_threshold
    else:
        noise_threshold_abs = noise_threshold

    # Mark peaks with their IDs
    for i in range(len(peaks[0])):
        peak_idx = tuple(peaks[d][i] for d in range(len(peaks)))
        labels[peak_idx] = i + 1

    # Prepare neighbors based on connectivity
    if data.ndim == 3:
        if connectivity == 1:
            neighbors = [(-1, 0, 0), (1, 0, 0), (0, -1, 0),
                        (0, 1, 0), (0, 0, -1), (0, 0, 1)]
        else:
            neighbors = [(dv, dy, dx) for dv in [-1, 0, 1]
                        for dy in [-1, 0, 1] for dx in [-1, 0, 1]
                        if not (dv == 0 and dy == 0 and dx == 0)]
    elif data.ndim == 2:
        if connectivity == 1:
            neighbors = [(-1, 0), (1, 0), (0, -1), (0, 1)]
        else:
            neighbors = [(dy, dx) for dy in [-1, 0, 1] for dx in [-1, 0, 1]
                        if not (dy == 0 and dx == 0)]
    else:
        raise ValueError(f"Data must be 2D or 3D, got {data.ndim}D")

    # Iteratively assign pixels via steepest ascent
    changed = True
    max_iterations = 1000
    iteration = 0

    while changed and iteration < max_iterations:
        changed = False
        iteration += 1

        for idx in np.ndindex(data.shape):
            if labels[idx] > 0:  # Already labeled
                continue

            current_val = data_clean[idx]
            if current_val <= 0:  # Skip non-positive values
                continue

            # Find steepest ascent neighbor
            best_neighbor = None
            best_val = current_val
            best_label = 0

            for neighbor_offset in neighbors:
                neighbor_idx = tuple(idx[i] + neighbor_offset[i]
                                    for i in range(len(idx)))

                if not all(0 <= neighbor_idx[i] < data.shape[i]
                          for i in range(len(idx))):
                    continue

                neighbor_val = data_clean[neighbor_idx]
                neighbor_label = labels[neighbor_idx]

                if neighbor_val > best_val:
                    best_neighbor = neighbor_idx
                    best_val = neighbor_val
                    best_label = 0
                elif neighbor_label > 0:
                    best_label = neighbor_label

            if best_neighbor is not None:
                # Follow steepest ascent with noise tolerance and look-ahead
                path_label = follow_ascent(data_clean, labels, best_neighbor,
                                          neighbors, noise_threshold_abs,
                                          lookahead_depth)
                labels[idx] = path_label
                changed = True
            elif best_label > 0:
                labels[idx] = best_label
                changed = True

    return labels



def follow_ascent(data, labels, start_idx, neighbors, noise_threshold=0.0,
                  lookahead_depth=3):
    """Follow steepest ascent from start_idx to find its peak.

    Uses noise tolerance and look-ahead to navigate around noise fluctuations.
    """
    current_idx = start_idx
    visited = set()

    while labels[current_idx] == 0:
        if current_idx in visited:
            return 0
        visited.add(current_idx)

        current_val = data[current_idx]
        best_neighbor = None
        best_val = current_val

        # First, try strict uphill
        for neighbor_offset in neighbors:
            neighbor_idx = tuple(current_idx[i] + neighbor_offset[i]
                                for i in range(len(current_idx)))

            if not all(0 <= neighbor_idx[i] < data.shape[i]
                      for i in range(len(current_idx))):
                continue

            neighbor_val = data[neighbor_idx]

            if neighbor_val > best_val:
                best_neighbor = neighbor_idx
                best_val = neighbor_val

        if best_neighbor is not None:
            current_idx = best_neighbor
            continue

        # If no uphill neighbor, try look-ahead to find a path through noise
        if noise_threshold > 0 or lookahead_depth > 0:
            lookahead_result = lookahead_search(data, labels, current_idx,
                                               neighbors, visited,
                                               noise_threshold, lookahead_depth,
                                               current_val)
            if lookahead_result is not None:
                path_label, next_idx = lookahead_result
                if path_label > 0:
                    return path_label
                if next_idx is not None:
                    current_idx = next_idx
                    continue

        # Stuck at local minimum
        return 0

    return labels[current_idx]


def lookahead_search(data, labels, current_idx, neighbors, visited,
                     noise_threshold, lookahead_depth, start_val,
                     depth=0, best_lookahead_val=None):
    """Search ahead to find a path through noise to higher peaks.

    Recursively looks ahead to find peaks beyond noise fluctuations.
    """
    if depth >= lookahead_depth:
        return None

    if best_lookahead_val is None:
        best_lookahead_val = start_val

    best_candidate = None
    best_candidate_val = best_lookahead_val
    best_labeled = None

    # Explore neighbors at this depth
    for neighbor_offset in neighbors:
        neighbor_idx = tuple(current_idx[i] + neighbor_offset[i]
                            for i in range(len(current_idx)))

        if not all(0 <= neighbor_idx[i] < data.shape[i]
                  for i in range(len(current_idx))):
            continue

        if neighbor_idx in visited:
            continue

        neighbor_val = data[neighbor_idx]
        neighbor_label = labels[neighbor_idx]

        # If we find a labeled peak, and the path isn't too steep downward, return it
        if neighbor_label > 0:
            if neighbor_val >= start_val - noise_threshold:
                return (neighbor_label, None)
            if best_labeled is None or neighbor_val > best_labeled[1]:
                best_labeled = (neighbor_label, neighbor_val)

        # Track best higher value found so far
        if neighbor_val > best_candidate_val:
            best_candidate = neighbor_idx
            best_candidate_val = neighbor_val

    # If we found a labeled peak, use it
    if best_labeled is not None:
        return (best_labeled[0], None)

    # If we found a higher value, recursively search from there
    if best_candidate is not None:
        visited_copy = visited.copy()
        visited_copy.add(current_idx)
        result = lookahead_search(data, labels, best_candidate, neighbors,
                                 visited_copy, noise_threshold, lookahead_depth,
                                 start_val, depth + 1, best_candidate_val)
        if result is not None:
            return result

    # Return the best direction to move, even if downhill slightly
    if best_candidate is not None:
        return (0, best_candidate)

    return None



def deriv_decimate_leaves(d, cube, meta,
                          fscale=2, sigdiscont=0.5,
                          nredun=2,
                          **kwargs):
    leaves = get_leaves(d)
    goodleaf = np.ones(len(leaves), dtype=bool)

    for i, leaf in enumerate(leaves):
        if not goodleaf[i] or (leaf.parent is None):
            continue
        parentobj = ppv_catalog([leaf.parent], meta, verbose=False)
        leafobj = ppv_catalog([leaf], meta, verbose=False)

        def reljump(key):
            return float((parentobj[key][0] - leafobj[key][0])
                         / leafobj[key][0])

        dmajor = reljump('major_sigma') > sigdiscont
        dminor = reljump('minor_sigma') > sigdiscont
        dsigv = reljump('v_rms') > sigdiscont
        dflux = reljump('flux') > (sigdiscont * fscale)
        goodleaf[i] = (dmajor + dminor + dsigv + dflux) >= nredun

    # Always keep the brightest leaf so that the structure retains at
    # least one kernel; otherwise its emission is left unassigned.
    if len(leaves) > 0:
        goodleaf[np.argmax([leaf.get_peak()[1] for leaf in leaves])] = True

    leaflist = []
    for i, leaf in enumerate(leaves):
        if goodleaf[i]:
            leaflist += [leaf]
    return(leaflist)


def cube_decomp(s, 
                minpix=5, 
                delta=2, 
                specfriends=1, 
                friends=3, 
                compactness=1, 
                method='watershed',
                sigdiscont=0.5,
                verbose=True,
                **kwargs):

    if method=='nodecomp':
        lbimage = s.mask.include()
        wslabel, _ = nd.label(lbimage)
        wslabel, _, _  = relabel_sequential(wslabel)
        asgn = SpectralCube(wslabel, s.wcs, header=s.header)
        return(asgn)

    maxes = alllocmax(s, friends=int(friends), specfriends=specfriends)

    indep = pruning.all_true([pruning.min_npix(minpix),
                              pruning.min_delta(delta),
                              pruning.contains_seeds(maxes)])

    d = Dendrogram.compute(s.filled_data[:].value,
                           verbose=verbose,
                           is_independent=indep)

    meta = {}
    meta['spatial_scale'] = s.header['CDELT2'] * u.deg
    meta['beam_major'] = s.beam.major
    meta['beam_minor'] = s.beam.minor
    meta['data_unit'] = s.unit
    meta['vaxis'] = 0
    meta['wcs'] = s.wcs

    lam = np.median(s.with_spectral_unit(u.mm,
                                         velocity_convention='radio').spectral_axis)
    meta['wavelength'] = lam

    wslabel = np.zeros(s.shape, dtype=int)    
    runmax = 0

    for trunk in d.trunk:
        v, y, x = trunk.indices()
        if trunk.is_leaf:
            wslabel[v,y,x] = runmax + 1
            runmax += 1
        else:
            if sigdiscont > 0:
                leaves = deriv_decimate_leaves(trunk, s, meta,
                                               sigdiscont=sigdiscont,
                                               **kwargs)
            else:
                leaves = get_leaves(trunk)
            if method == 'leavesonly':
                if sigdiscont > 0:
                    # if we decimated kernels, we need to 
                    # recalculate dendrogram only the remaining leaves
                    if len(leaves) == 0:
                        for struct in [trunk, *trunk.descendants]:
                            v, y, x = struct.indices()
                            wslabel[v, y, x] = runmax + 1
                        runmax += 1
                    else:
                        mask = np.zeros(s.shape, dtype=bool)
                        for struct in [trunk, *trunk.descendants]:
                            v, y, x = struct.indices()
                            mask[v, y, x] = True
                        slc = (nd.find_objects(mask))[0]
                        subcube = s[slc]
                        peaks = [leaf.get_peak()[0] for leaf in leaves]
                        maxes = list(tuples_to_arrays(peaks))
                        slcoffset = np.array([s.start for s in slc])
                        for i in [0, 1, 2]:
                            maxes[i] = maxes[i] - slcoffset[i]
                        maxes = tuple(maxes)
                        indep = pruning.all_true([pruning.min_npix(minpix),
                                                  pruning.min_delta(delta),
                                                  pruning.contains_seeds(maxes)])
                        subd = Dendrogram.compute(subcube.filled_data[:].value,
                                                  verbose=verbose,
                                                  is_independent=indep)
                        print('Recomputing leaves for {0} leaves'.format(len(leaves)))
                        for struct in subd.all_structures:
                            if struct.is_leaf:
                                v, y, x = struct.indices()
                                wslabel[v + slcoffset[0], 
                                        y + slcoffset[1], 
                                        x + slcoffset[2]] = runmax + 1
                                runmax += 1
                else:
                    for leaf in leaves:
                        v, y, x = leaf.indices()
                        wslabel[v, y, x] = runmax + 1
                        runmax += 1

            else:
                peaks = [leaf.get_peak()[0] for leaf in leaves]
                leaves = tuples_to_arrays(peaks)
                vals = s.filled_data[v, y, x].value
                lbimage = np.zeros(s.shape)
                lbimage[v,y,x] = vals 
                slcs = (nd.find_objects((lbimage != 0).astype(int)))[0]
                
                label = np.zeros(s.shape, dtype=int)
                for i in np.arange(len(leaves[0])):
                    label[leaves[0][i], leaves[1][i], leaves[2][i]] = i + 1

                sublbimage = lbimage[slcs]
                labelmask = sublbimage != 0
                sublabel = label[slcs]
                if method == 'random_walker':
                    sublabel[~labelmask] = -1
                    sublabel = random_walker(sublbimage, sublabel)
                    sublabel[~labelmask] = 0
                elif method == 'fellwalker':
                    noise_threshold = kwargs.pop('noise_threshold', 0.0)
                    lookahead_depth = kwargs.pop('lookahead_depth', 3)
                    sublabel = fellwalker(sublbimage, leaves, connectivity=1,
                                         noise_threshold=noise_threshold,
                                         lookahead_depth=lookahead_depth)
                    sublabel[~labelmask] = 0
                elif method == 'watershed':
                    # watershed floods from minima, so invert to grow from peaks
                    sublabel = watershed(-sublbimage, markers=sublabel,
                                        compactness=compactness,
                                        mask=labelmask)
                sublabel, _,_ = relabel_sequential(sublabel)
                mxlabel = np.max(sublabel)
                sublabel[sublabel != 0] += runmax
                wslabel[slcs] += sublabel
                runmax += mxlabel

    # This shouldn't be needed, but I'm paranoid.
    wslabel, _, _  = relabel_sequential(wslabel)
    ncld = np.max(wslabel)

    # Be parsimonious about bit depth
    if ncld > 32767:
        wslabel = wslabel.astype(np.int32)
    else:
        wslabel = wslabel.astype(np.int16)

    asgn = fits.PrimaryHDU(wslabel, header=s.header)
    return(asgn)
