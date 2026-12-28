#!/usr/bin/env python3
#--coding:utf-8 --
"""
2020-03-08: update density
2020-09-13: update multiple window size added
2022-05-19: fix small bugs
2022-06-16: remove Hi-C support as not perform well due to cutoffs
"""

#sys
import json
from copy import deepcopy

#3rd library
import numpy as np
import pandas as pd
from tqdm import tqdm
from joblib import Parallel, delayed

#cLoops2
from cLoops2.ds import XY,Domain
from cLoops2.io import parseIxy, doms2txt, doms2bed
from cLoops2.cmat import getObsMat, xy2dict, dict2mat
from cLoops2.settings import *


def calcSS(f, bs=20000, winSize=500000, cut=0,mcut=-1):
    """
    Calculation of segregation score, output as .bedGraph file.
    @param bs: bin size
    @param winSize: sliding matrix width half size
    @param cut: distance cutoff for PETs
    """
    key, mat = parseIxy(f, cut=cut,mcut=mcut)
    matstart = np.min(mat)
    matend = np.max(mat)
    start = matstart + winSize
    end = matend - winSize
    bins = int((end - start) / bs)
    #convert to sparse contact matrix
    mat = xy2dict(mat, s=matstart, e=matend, r=bs)
    mat = dict2mat(mat)
    print(
        "caculating from %s to %s of %s bins for segregation score with bin size of %s and window size of %s"
        % (start, end, bins, bs,winSize))
    # Precompute log2(x + 1) once on sparse nonzeros (since log2(0 + 1) == 0)
    log_mat = mat.tocsr(copy=True)
    log_mat.data = np.log2(log_mat.data + 1.0)
    rs = []
    ss = []
    for i in tqdm(range(bins)):
        x = start + i * bs
        s = x - winSize
        e = x + winSize
        #releative position in contact matrix
        s = int( (s - matstart)/bs )
        e = int( (e - matstart)/bs ) +1
        nmat = log_mat[s:e, s:e].toarray()
        half = nmat.shape[0] // 2
        # Compute only the bottom-left cross-correlation block (exact match to corrcoef[half+1:, :half])
        top = nmat[:half]
        bot = nmat[half + 1:]
        top_c = top - top.mean(axis=1, keepdims=True)
        bot_c = bot - bot.mean(axis=1, keepdims=True)
        top_n = np.linalg.norm(top_c, axis=1)
        bot_n = np.linalg.norm(bot_c, axis=1)
        denom = np.outer(bot_n, top_n)
        with np.errstate(divide="ignore", invalid="ignore"):
            corr = np.where(denom > 0, np.dot(bot_c, top_c.T) / denom, 0.0)
        corr[corr < 0] = 0.0
        ss.append(corr.mean())
        r = [key[0], x, x + bs]
        rs.append(r)
    ss = np.array(ss)
    ss = (ss - np.mean(ss))/np.std(ss)
    for i, r in enumerate(rs):
        r.append(ss[i])
    return key, rs


def writeSS2Bdg(rs, fout):
    """
    Write segragation score as bedGraph file.
    """
    with open(fout, "w") as fo:
        for r in rs:
            fo.write("\t".join(list(map(str, r))) + "\n")


def callDom(key, rs, bs, ws, cut=0, lencut=10):
    """
    Call domain based on caculated segragation score.
    """
    #find domains
    doms = []
    i = 0
    while i < len(rs):
        if rs[i][-1] > cut:
            j = i + 1
            p = -1
            while j < len(rs):
                if rs[j][-1] > cut:
                    p = j
                    j += 1
                else:
                    break
            if p > i and rs[p][2] - rs[i][1] > lencut * bs:
                dom = Domain()
                dom.chrom = rs[i][0]
                dom.start = rs[i][1]
                dom.end = rs[p][2]
                dom.length = dom.end - dom.start
                dom.ss = np.mean([t[-1] for t in rs[i:p + 1]])
                dom.bs = bs
                dom.ws = ws
                dom.significant = True
                doms.append(dom)
            i = j
        else:
            i = i + 1
    return "-".join(key), doms


def compDoms(doma,domb,lrcut=0.9):
    """
    Compare if is quite close same domains.
    If quite close, whether use doma to replace domb.
    """
    if doma.chrom != domb.chrom:
        return False, None
    #overlapped domains
    if domb.start <= doma.start <= domb.end or domb.start <= doma.end <= domb.end or doma.start <= domb.start <= doma.end or doma.start <= domb.end <= doma.end:
        start = max(doma.start,domb.start)
        end = min(doma.end,domb.end)
        length = max(doma.length,domb.length)
        if (end-start)/length > lrcut :
            if doma.ss > domb.ss:
                return True, doma
            return True, None
    return False, None
 

def combineDoms(doms, doms2, lrcut=0.9):
    """
    Combine domains.
    """
    #doms binsize is smaller than doms2
    for key in doms2.keys():
        if key not in doms:
            doms[key] = doms2[key]
        else:
            #add no overlapped
            for doma in doms2[key]:
                flag = False
                for i, domb in enumerate(doms[key]):
                    flag2,n = compDoms(doma,domb,lrcut) #if highly overlapped and similar, do not add the new record
                    if flag2:
                        flag = True
                        if n is not None:
                            doms[key][i] = doma #replace 
                        break
                    else:
                        continue
                #no overlapped or almost the same
                if flag == False:
                    doms[key].append(doma)
    return doms


def quantifyDom(f, doms, tot,cut=0,mcut=-1,strict=False,tcut=1000):
    """
    Quantify domains
    """
    key, mat = parseIxy(f, cut=cut,mcut=mcut)
    if mat.shape[0] == 0:
        print(
            "No PETs found in %s maybe due to distance cutoff for PET > %s <%s." %
            (fixy, cut,mcut))
        return None, None
    #mean density of the chromosome
    md = mat.shape[0] / (np.max(mat)-np.min(mat))
    xy = XY(mat[:, 0], mat[:, 1])
    print("Quantify %s domains from %s" % (len(doms), key))
    ndoms = []
    for dom in tqdm(doms):
        t = xy.queryPeak(dom.start, dom.end)
        b = xy.queryPeakBoth(dom.start, dom.end)
        n = t.difference(b)
        if len(b) < tcut:
            dom.significant = False
        if len(n) > 0:
            e = len(b) / float(len(n))
        else:
            e = 100
        if len(b) < len(n):
            dom.significant = False
        #not quite enriched
        #affect a lot
        if strict:
            #too few reads
            if len(b) / dom.length < md * 2:
                dom.significant = False
        else:
            if len(b) / dom.length < md :
                dom.significant = False
        dom.totalPETs = len(b) + len(n)
        dom.withinDomainPETs = len(b)
        dom.enrichmentScore = e
        dom.density = dom.withinDomainPETs/float(tot)/float(dom.length)*10**9
        ndoms.append( dom )
    return key, ndoms



def callDomains(
        metaf,
        fout,
        logger,
        bs=[5000, 10000],
        ws=[500000],
        cut=0,
        mcut=-1,
        cpu=1,
        strict=False,
):
    """
    Call domains main funciton.
    @param metaf: str, petMeta.json file for calling peaks
    @param fout: str, output file prefix
    @param bs: list of int, bin size for calling domains
    @param ws: list of int, window size for caculating segregation score
    """
    meta = json.loads(open(metaf).read())
    doms = {}  #candidate doamins
    bs.sort()
    tot = meta["Unique PETs"]
    for binSize in bs:
        for winSize in ws:
            #caculating scores
            ds = Parallel(n_jobs=cpu,backend="multiprocessing")(delayed(calcSS)(
                meta["data"]["cis"][key]["ixy"],
                bs=binSize,
                winSize=winSize,
                cut=cut,
                mcut=mcut,
            ) for key in meta["data"]["cis"].keys())
            rs = []
            for d in ds:
                rs.extend(d[1])
            writeSS2Bdg(rs, fout + "_domains_SS_binSize%sk_winSize%sk.bdg" % (binSize / 1000,winSize/1000))
            #call domains
            ds = {d[0]: d[1] for d in ds}
            ds = Parallel(n_jobs=cpu,backend="multiprocessing")(delayed(callDom)(key, ds[key], binSize,winSize)
                                      for key in ds.keys())
            doms_2 = {d[0]: d[1] for d in ds}
            doms = combineDoms(doms, doms_2)
    #furthur quantify domains
    ds = Parallel(n_jobs=cpu,backend="multiprocessing")(delayed(quantifyDom)(
        meta["data"]["cis"][key]["ixy"],
        doms[key],
        tot,
        cut,
        mcut,
        strict,
    ) for key in doms.keys())
    doms = []
    for d in ds:
        doms.extend(d[1])
    #output domains
    doms2txt(doms, fout + "_domains.txt")
    doms2bed(doms, fout + "_domains.bed")
