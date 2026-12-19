from operator import index

import numpy as np
from scipy.spatial.distance import cdist


_DISTANCE_BLOCK = 1024  # At most 8 MiB of pair distances per cdist call.


class FarthestPointSample:
    """Farthest point sampler

    Example:

    1. Select points from random 2d points:

    >>> data = np.random.randn(100000, 2)
    >>> selector = FarthestPointSample(min_distance=0.05)
    >>> indices = selector.select(data)

    2. Select atoms with structure descriptors

    Suppose we already have frames to be selected and a NEP calculator. 
    In fact, you can get descriptors by any other method, such as SOAP.

    >>> des = np.array([np.mean(calc.get_property('descriptor', atoms), axis=0) for atoms in frames])
    # Use average of each atomic descriptors to get structure descriptors, shape: (Nframes, Ndescriptor)
    >>> sampler = FarthestPointSample()
    >>> indices = sampler.select(des, [])
    >>> selected_structures = [frames[i] for  i in indices]

    3. Select atoms with atomic latent descriptors
    
    >>> lat = np.concatenate([calc.get_property('latent', atoms) for atoms in frames])
    # shape: (Natoms, Nlatent)
    >>> comesfrom = np.concatenate([[i] * len(atoms) for i, atoms in enumerate(frames)])
    # shape: (Natoms, )  the ith data in lat belong to the atoms: frames[comesfrom[i]]
    >>> sampler = FarthestPointSample()
    >>> indices = [comesfrom[i] for i in sampler.select(lat, [])]
    >>> indices = set(indices)  # remove repeated indices because two points may come from the same structure
    >>> selected_structures = [frames[i] for  i in indices]

    """
    def __init__(self, min_distance=0.1, metric='euclidean', metric_para=None):
        """Initial the sampler

        Args:
            min_distance (float, optional): minimum distance between selected data. Defaults to 0.1.
            metric (str, optional): metric of distance between data. 
                Defaults to 'euclidean'. Any metric can be used by 'scipy.spatial.distance.cdist' 
                such as 'cosine', 'minkowski' can also be used.
            metric_para (dict, optional): Extra arguments to metric. 
                Defaults to {}.

            More information about metric can be found: https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.distance.cdist.html
        """
        self.min_distance = min_distance
        self.metric = metric
        self.metric_para = dict(metric_para) if metric_para is not None else {}

    def _metric_parameters(self, candidates, references):
        # Match a full initial cdist when SciPy estimates the scale/covariance.
        # Reuse that definition of distance for every block and subsequent center.
        params = self.metric_para.copy()
        name = self.metric.lower() if isinstance(self.metric, str) else getattr(self.metric, '__name__', '')
        if name in ('seuclidean', 'se', 's', 'test_seuclidean') and params.get('V') is None:
            points = np.vstack((candidates, references)).astype(np.float64, copy=False)
            params['V'] = points.var(axis=0, ddof=1)
        elif name in ('mahalanobis', 'mahal', 'mah', 'test_mahalanobis') and params.get('VI') is None:
            points = np.vstack((candidates, references)).astype(np.float64, copy=False)
            if len(points) <= points.shape[1]:
                raise ValueError("Mahalanobis distance needs more observations than dimensions")
            params['VI'] = np.linalg.inv(np.atleast_2d(np.cov(points.T))).T
        return params

    def select(self, new_data, now_data=None, min_distance=None, min_select=1, max_select=None):
        """Select distinct candidate indices farthest from the existing and selected points.

        Args:
            new_data (2d list or array): A series of points to be selected
            now_data (2d list or array): Points already in the dataset. 
                Defaults to []. (No existed data)
            min_distance (float, optional): 
                Stop when every remaining point is within this distance, subject to min_select.
                Defaults to None (use the self.min_distance)
            min_select (int, optional): Minimal numbers of points to be selected. This may cause
                some distance between points less than given min_distance.
                Defaults to 1.
            max_select (int, optional): Maximum numbers of points to be selected. 
                Defaults to None. The maximum and the number of candidates cap min_select.

        Returns:
            A list of int: index of selected points
        """
        threshold = self.min_distance if min_distance is None else min_distance
        n = len(new_data)
        limit = n if max_select is None else min(index(max_select), n)
        minimum = index(min_select)
        if minimum < 0 or limit < 0:
            raise ValueError("min_select and max_select must be nonnegative")
        if limit == 0:
            return []
        candidates = np.asarray(new_data)
        if candidates.ndim != 2:
            raise ValueError("new_data must be a two-dimensional array")
        selected = []
        if now_data is None or len(now_data) == 0:
            selected.append(0)
            if limit == 1:
                return selected
            references = candidates[:1]
        else:
            references = np.asarray(now_data)

        params = self._metric_parameters(candidates, references)
        distances = np.full(n, np.inf)
        for start in range(0, n, _DISTANCE_BLOCK):
            stop = start + _DISTANCE_BLOCK
            nearest = distances[start:stop]
            for ref_start in range(0, len(references), _DISTANCE_BLOCK):
                block = cdist(candidates[start:stop], references[ref_start:ref_start + _DISTANCE_BLOCK],
                              metric=self.metric, **params)
                np.minimum(nearest, block.min(axis=1), out=nearest)
        if selected:
            distances[0] = -np.inf
        while len(selected) < limit:
            i = int(np.argmax(distances))
            if np.isnan(distances[i]):
                raise ValueError("The distance metric is undefined for some candidate/reference pairs")
            if len(selected) >= minimum and distances[i] <= threshold:
                break
            selected.append(i)
            if len(selected) == limit:
                break
            update = cdist(candidates, candidates[i:i+1], metric=self.metric, **params)
            np.minimum(distances, update[:, 0], out=distances)
            distances[i] = -np.inf
        return selected
