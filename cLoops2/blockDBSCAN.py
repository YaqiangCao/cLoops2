#--coding:utf-8 --
"""
20200408: no more trying to adjust the algorithm
"""


from collections import deque
import numpy as np


class blockDBSCAN:
    """
    The major class of the blockDBSCAN algorithm, belong to CAO Yaqiang & CHEN Zhaoxiong.

    """

    def __init__(self, mat, eps, minPts):
        """
        @param mat: the raw or normalized [pointId,X,Y] data matrix
        @type mat : np.array
        @param eps: The clustering distance threshold, key parameter in DBSCAN.
        @type eps: float
        @param minPts: The min point in neighbor to define a core point, key 
                parameter in DBSCAN.
        @type minPts: int
        """
        #: build the data in the class for global use
        self.eps = eps
        self.minPts = minPts
        #: cell width, city block distance
        self.cw = self.eps
        self._grid_dist_cache = {}
        #: build the square index for quick neighbor search
        self.buildGrids(mat)
        #: remove noise grids
        self.removeNoiseGrids()
        #: convert grids into points
        self.centerGrids()
        #: get the clusters
        self.callClusters()
        self.getLabels()
        del self.Gs, self.Gs3, self.ps, self._grid_dist_cache

    def getDist(self, x, y):
        """
        Basic function 1, city block distance funciton.
        """
        return abs(x[0] - y[0]) + abs(x[1] - y[1])

    def getNearbyGrids(self, cell):
        """
        Basic funciton 2, 9 grid as searching neghbors, grid width is eps.
        """
        x, y = cell
        gs = self.Gs
        keys = (
            (x, y - 1), (x, y + 1), (x - 1, y), (x + 1, y),
            (x - 1, y - 1), (x - 1, y + 1), (x + 1, y - 1), (x + 1, y + 1),
        )
        return [key for key in keys if key in gs]

    def buildGrids(self, mat):
        """
        Algorithm 1: Construct the grids.
        @param mat: the raw or normalized [pointId,X,Y] data matrix
        """
        arr = np.asarray(mat)
        pids = arr[:, 0]
        xs = arr[:, 1]
        ys = arr[:, 2]
        minX = xs.min()
        minY = ys.min()
        nxs = ((xs - minX) / self.cw).astype(np.int64) + 1
        nys = ((ys - minY) / self.cw).astype(np.int64) + 1
        Gs = {}
        ps = {}
        for pid, x, y, nx, ny in zip(
            pids.tolist(), xs.tolist(), ys.tolist(), nxs.tolist(), nys.tolist()
        ):
            cell = (nx, ny)
            if cell in Gs:
                Gs[cell].append(pid)
            else:
                Gs[cell] = [pid]
            ps[pid] = (x, y)
        self.Gs, self.ps = Gs, ps

    def removeNoiseGrids(self):
        """
        Algorithm 3: Remove noise grid according to KNN and get the obvious core points and core grids.
        """
        gs = self.Gs
        min_pts = self.minPts
        tode2 = set()
        for cell, pids in gs.items():
            total = len(pids)
            if total < min_pts:
                for cellj in self.getNearbyGrids(cell):
                    total += len(gs[cellj])
                    if total >= min_pts:
                        break
            if total < min_pts:
                tode2.add(cell)
        tode = []
        for cell in tode2:
            if all(nb in tode2 for nb in self.getNearbyGrids(cell)):
                tode.append(cell)
        ps = self.ps
        for cell in tode:
            for p in gs[cell]:
                del ps[p]
            del gs[cell]

    def centerGrids(self):
        """
        Algorithm 4: convert each grid into a point, and then cluster grids.
        """
        Gs3 = {}
        ps = self.ps
        for cell, pids in self.Gs.items():
            x = 0.0
            y = 0.0
            for pid in pids:
                px, py = ps[pid]
                x += px
                y += py
            n = len(pids)
            Gs3[cell] = [x / n, y / n, n, -1]
        self.Gs3 = Gs3

    def callClusters(self):
        """
        Algorithm 4: Do DBSCAN clustering by go through all points in the sets.
        """
        #: clustering id, noise is -2 and unclassified point is -1.
        clusterId = 0
        keys = [
            k[0]
            for k in sorted(
                self.Gs3.items(), key=lambda k: k[1][2], reverse=True
            )
        ]
        for key in keys:
            if self.Gs3[key][-1] == -1:
                if self.expandCluster(key, clusterId):
                    clusterId += 1

    def getLabels(self):
        #remove the noise and unclassified points
        labels = {}
        for c, info in self.Gs3.items():
            cid = info[-1]
            if cid == -2:
                continue
            for p in self.Gs[c]:
                labels[p] = cid
        self.labels = labels

    def expandCluster(self, pointKey, clusterId):
        """
        Search connection for given point to others.
        @param pointKey: the key in self.dataPoints
        @type pointKey: 
        @param clusterId: the cluster id for the current
        @type clusterId: int
        @return: bool
        """
        seeds, near_sum = self.regionQuery(pointKey)
        if near_sum < self.minPts:
            self.Gs3[pointKey][-1] = -2
            return False
        else:
            gs3 = self.Gs3
            for key in seeds:
                gs3[key][-1] = clusterId
            queue = deque(seeds)
            while queue:
                currentP = queue.popleft()
                result, near_sum = self.regionQuery(currentP)
                if near_sum < self.minPts:
                    continue
                if len(result) >= 2:
                    for key in result[1:]:
                        if gs3[key][-1] in (-1, -2):
                            gs3[key][-1] = clusterId
                            queue.append(key)
            return True

    def getGridDist(self, keya, keyb):
        """
        Check if any point in cell keya is within L1 distance eps of any point in cell keyb.
        """
        pair = (keya, keyb) if keya < keyb else (keyb, keya)
        cached = self._grid_dist_cache.get(pair)
        if cached is not None:
            return cached
        ps = self.ps
        eps = self.eps
        pa = self.Gs[keya]
        pb = self.Gs[keyb]
        if len(pa) * len(pb) <= 64:
            pts_b = [ps[q] for q in pb]
            for p in pa:
                px, py = ps[p]
                for qx, qy in pts_b:
                    if abs(px - qx) + abs(py - qy) <= eps:
                        self._grid_dist_cache[pair] = True
                        return True
            self._grid_dist_cache[pair] = False
            return False
        arr_a = np.array([ps[p] for p in pa], dtype=np.float64)
        arr_b = np.array([ps[q] for q in pb], dtype=np.float64)
        # Bounding-box L1 quick rejection
        dx = max(0.0, arr_a[:, 0].min() - arr_b[:, 0].max(), arr_b[:, 0].min() - arr_a[:, 0].max())
        dy = max(0.0, arr_a[:, 1].min() - arr_b[:, 1].max(), arr_b[:, 1].min() - arr_a[:, 1].max())
        if dx + dy > eps:
            self._grid_dist_cache[pair] = False
            return False
        # Exact chunked vectorized L1 check
        found = False
        for i in range(0, len(arr_a), 64):
            chunk = arr_a[i : i + 64]
            d = np.abs(chunk[:, 0:1] - arr_b[:, 0]) + np.abs(chunk[:, 1:2] - arr_b[:, 1])
            if np.any(d <= eps):
                found = True
                break
        self._grid_dist_cache[pair] = found
        return found

    def regionQuery(self, pointKey):
        """
        Find the related points to the queried point, city block distance is used.
        @param pointKey: the key in self.dataPoints
        @type pointKey:
        @return: list
        """
        p = self.Gs3[pointKey]
        px, py = p[0], p[1]
        eps = self.eps
        gs3 = self.Gs3
        result = [pointKey]
        psum = p[2]
        for q in self.getNearbyGrids(pointKey):
            if q == pointKey:
                continue
            qq = gs3[q]
            if abs(px - qq[0]) + abs(py - qq[1]) <= eps or self.getGridDist(pointKey, q):
                result.append(q)
                psum += qq[2]
        return result, psum
