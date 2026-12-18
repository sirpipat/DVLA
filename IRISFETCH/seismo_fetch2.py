#!/usr/bin/env python3

import pandas as pd
import numpy as np
import time
import os
import argparse
import traceback
from obspy import UTCDateTime, Stream, Trace
from obspy.clients.fdsn import Client
from obspy.clients.fdsn.header import FDSNNoServiceException
from obspy.geodetics import gps2dist_azimuth

"""
seismo_fetch.py

Query seismic data and station metadata saved to files.

Usage (CLI):
    python seismo_fetch.py --fname quries.csv --client IRIS --outdir ./data --format mseed

Import:
    from seismo_fetch import all

Query table
-----------
Required columns:
    network, station, location, channel, starttime, endtime

Optional columns (leave blank where not needed):
    azimuth      Direction (degrees clockwise from north) of the horizontal
                 component to produce. If filled, it overrides the last letter
                 of `channel`; only the band/instrument code (first two
                 letters, e.g. BH) of `channel` is used.
    backazimuth  Direction from the station toward the source, in degrees.
                 Needed for R and T components.
    evla, evlo   Source latitude/longitude. Used to compute the back azimuth
                 when `backazimuth` is blank.

The last letter of `channel` selects what is produced:
    Z            vertical, downloaded as is
    N, E         true north-south / east-west, rotated from whatever
                 horizontals the station had (N/E or 1/2) at each time
    R, T         radial (positive away from the source) / transverse,
                 same sign convention as ObsPy's rotate("NE->RT")
    anything else (1, 2, 3, ...)  downloaded as is, no rotation (old behaviour)
Rows with `azimuth` filled produce a horizontal component along that azimuth.

Rotated output is labelled with the requested channel code (e.g. BHN, BHR),
or <band>_az<azimuth> for azimuth rows (e.g. BH_az45).

Last modified by spipatprathanporn@ucsd.edu, 09/19/2026
"""

HORIZONTAL_CODES = "12NE"


def project_pair(d1, a1, d2, a2, theta):
    """
    Project two horizontal records onto the horizontal direction `theta`.

    d1, d2 : arrays recorded along azimuths a1, a2 (degrees clockwise from
             north). The two directions need not be orthogonal or right-handed,
             only not parallel.
    theta  : azimuth (degrees clockwise from north) of the wanted component.
    """
    a1, a2, theta = np.radians([a1, a2, theta])
    # each record is d_i = u . e(a_i), with u the horizontal ground motion
    # and e(a) = (east, north) = (sin a, cos a); solve for u, then take u . e(theta)
    m = np.array([[np.sin(a1), np.cos(a1)],
                  [np.sin(a2), np.cos(a2)]])
    coef = np.linalg.solve(m.T, np.array([np.sin(theta), np.cos(theta)]))
    return coef[0] * np.asarray(d1, dtype=float) + coef[1] * np.asarray(d2, dtype=float)


def common_rate(rates, rtol=1e-4):
    """
    One sampling rate for a set of nominally equal rates, or None if they
    really differ (relative spread above `rtol`). The result is rounded to
    3 decimals when that stays within tolerance, so 40.0 and 39.99998 give 40.0.
    """
    rates = np.asarray(rates, dtype=float)
    ref = float(np.mean(rates))
    if np.max(np.abs(rates - ref)) > rtol * ref:
        return None
    snapped = round(ref, 3)
    return snapped if np.max(np.abs(rates - snapped)) <= rtol * snapped else ref


def target_azimuth(comp, azimuth, backazimuth):
    """Azimuth (deg clockwise from north) of the requested horizontal component."""
    if azimuth is not None:
        return azimuth % 360
    if comp == "N":
        return 0.0
    if comp == "E":
        return 90.0
    # ObsPy convention: R is positive away from the source,
    # T is 90 degrees clockwise from R.
    if comp == "R":
        return (backazimuth + 180) % 360
    if comp == "T":
        return (backazimuth - 90) % 360
    raise ValueError(f"unknown horizontal component: {comp}")


def project_horizontals(st, inv, theta, out_chan):
    """
    Turn the horizontal traces in `st` into one component along azimuth `theta`.

    Orientations come from the station metadata `inv`, per trace and time, so
    this works across an epoch where the horizontals change from N/E to 1/2.
    Returns a Stream with the channel code `out_chan`.
    """
    horiz = []
    for tr in st:
        if tr.stats.channel[2] not in HORIZONTAL_CODES:
            continue
        try:
            orient = inv.get_orientation(tr.id, tr.stats.starttime)
        except Exception:
            print(f"no orientation in metadata for {tr.id}, skipping it")
            continue
        if abs(orient["dip"]) > 5:
            print(f"warning: {tr.id} has dip {orient['dip']}, not horizontal")
        horiz.append((tr, orient["azimuth"]))

    pieces = []
    for i in range(len(horiz)):
        for j in range(i + 1, len(horiz)):
            (t1, a1), (t2, a2) = horiz[i], horiz[j]
            s1, s2 = t1.stats, t2.stats
            if (s1.network, s1.station, s1.location, s1.channel[:2]) != \
               (s2.network, s2.station, s2.location, s2.channel[:2]):
                continue
            if s1.channel == s2.channel:
                continue
            if common_rate([s1.sampling_rate, s2.sampling_rate]) is None:
                continue
            if abs(np.sin(np.radians(a1 - a2))) < 0.5:
                continue  # roughly parallel, cannot be a horizontal pair
            t0 = max(s1.starttime, s2.starttime)
            t1_end = min(s1.endtime, s2.endtime)
            if t1_end <= t0:
                continue
            x = t1.slice(t0, t1_end, nearest_sample=True)
            y = t2.slice(t0, t1_end, nearest_sample=True)
            if abs(x.stats.starttime - y.stats.starttime) > 0.5 / s1.sampling_rate:
                print(f"warning: {t1.id} and {t2.id} samples are not aligned, skipping")
                continue
            n = min(len(x.data), len(y.data))
            if n == 0:
                continue
            out = project_pair(x.data[:n], a1, y.data[:n], a2, theta)
            pieces.append(Trace(data=out, header={
                "network": s1.network, "station": s1.station,
                "location": s1.location, "channel": out_chan,
                "sampling_rate": s1.sampling_rate,
                "starttime": x.stats.starttime}))

    out = Stream(pieces)
    if len(out) > 1:
        # epochs can report sampling rates that differ by float noise
        # (e.g. 1.7e-5 Hz at 40 Hz), which merge() rejects: use one rate
        rate = common_rate([tr.stats.sampling_rate for tr in out])
        if rate is None:
            print("warning: sampling rates differ too much to merge, "
                  "keeping the pieces as separate traces")
            return out
        for tr in out:
            tr.stats.sampling_rate = rate
        out.sort()
        out.merge(method=1)   # join pieces from adjacent epochs
        out = out.split()     # keep real gaps as separate traces
    return out


def _num(row, key):
    """Optional numeric cell: float, or None if the column is missing/blank."""
    if key not in row.index:
        return None
    val = pd.to_numeric(row[key], errors="coerce")
    return None if pd.isna(val) else float(val)


def _retry(fn, what, index, retries=3):
    """Call fn(); retry with backoff on service/value errors. None means give up."""
    delay = 1
    for attempt in range(retries):
        try:
            return fn()
        except (FDSNNoServiceException, ValueError):
            if attempt < retries - 1:
                print(f"Throttled. Retrying row {index} in {delay}s...")
                time.sleep(delay)
                delay *= 2  # Exponential backoff
                continue
            print("failed to download", what)
            return None
        except Exception:
            traceback.print_exc()
            print("not available:", what)
            return None


def _cli():
    p = argparse.ArgumentParser(description="Query seismic data and station metadata saved to files.")
    p.add_argument("--fname", type=str, required=True, help="File name of the query table")
    p.add_argument("--client", type=str, default="IRIS", help="FDSN client name (IRIS, GFZ, etc.)")
    p.add_argument("--outdir", type=str, default=".", help="output directory")
    p.add_argument("--format", type=str, default="mseed", choices=["mseed", "sac"])
    args = p.parse_args()

    client = Client(args.client)
    outdir = args.outdir
    format = args.format

    df = pd.read_csv(args.fname, dtype={"location": str, "channel": str})
    df["location"] = df["location"].fillna("")   # blank location is read as NaN

    os.makedirs(outdir, exist_ok=True)

    inv = {}
    raw_cache = {}   # one download of the band's channels serves N, E, R and T rows
    for index, row in df.iterrows():
        netcode = row['network']
        stacode = row['station']
        loc = row['location']
        chan = row['channel']
        starttime = UTCDateTime(row['starttime'])
        endtime = UTCDateTime(row['endtime'])

        band = chan[:2]
        comp = chan[2:3].upper()
        azimuth = _num(row, "azimuth")
        rotate = azimuth is not None or comp in ("N", "E", "R", "T")
        label = f"{band}_az{azimuth:g}" if azimuth is not None else chan

        # station geographical position
        staname = f"{netcode}.{stacode}"
        # find station if it does not exist in the inventory yet
        if not staname in inv:
            dat = client.get_stations(starttime=starttime, endtime=endtime,
                                      network=netcode, station=stacode, level="station")
            inv[staname] = {"latitude": dat[0][0].latitude,
                            "longitude": dat[0][0].longitude,
                            "elevation": dat[0][0].elevation}

        # target direction of the horizontal component
        theta = None
        if rotate:
            baz = _num(row, "backazimuth")
            if azimuth is None and comp in ("R", "T") and baz is None:
                evla, evlo = _num(row, "evla"), _num(row, "evlo")
                if evla is None or evlo is None:
                    print(f"row {index}: {chan} needs backazimuth or evla/evlo, skipping")
                    continue
                # direction from the station toward the source
                baz = gps2dist_azimuth(evla, evlo,
                                       inv[staname]["latitude"],
                                       inv[staname]["longitude"])[2]
            theta = target_azimuth(comp, azimuth, baz)

        # response (and, for rotated rows, orientations) for the channels involved
        resp_chan = f"{band}?" if rotate else chan
        print(f"Downloading {netcode}.{stacode}.{loc}.{label}...")
        inv_resp = _retry(
            lambda: client.get_stations(network=netcode, station=stacode,
                                        location=loc or "*", channel=resp_chan,
                                        starttime=starttime, endtime=endtime,
                                        level="response"),
            f"response for {netcode}.{stacode}.{loc}.{label}", index)
        if inv_resp is None:
            continue
        resp_fname = f"{netcode}.{stacode}.{loc}.{label}.{starttime.isoformat()}_{endtime.isoformat()}.sacpz"
        resp_path = os.path.join(outdir, resp_fname)
        try:
            inv_resp.write(resp_path, format="SACPZ")
        except Exception:
            traceback.print_exc()
            print("no response available for:", netcode, stacode, loc, label)
            continue
        print("response downloaded:", resp_path)
        print("RESPONSE SAVED:", resp_path)
        # Be a polite scraper: rest 0.5 seconds between iterations
        time.sleep(0.5)

        if rotate:
            # plain strings, so the key never calls UTCDateTime.__hash__
            key = (netcode, stacode, loc, band,
                   starttime.isoformat(), endtime.isoformat())
            if key not in raw_cache:
                raw_cache[key] = _retry(
                    lambda: client.get_waveforms(netcode, stacode, loc, f"{band}?",
                                                 starttime, endtime),
                    f"waveform for {netcode}.{stacode}.{loc}.{band}?", index)
                time.sleep(0.5)
            raw = raw_cache[key]
            if raw is None:
                continue
            tr = project_horizontals(raw, inv_resp, theta, label)
        else:
            tr = _retry(
                lambda: client.get_waveforms(netcode, stacode, loc, chan, starttime, endtime),
                f"waveform for {netcode}.{stacode}.{loc}.{chan}", index)
            time.sleep(0.5)
            if tr is None:
                continue

        if len(tr) <= 0:
            print("failed to download waveform for:", netcode, stacode, loc, label)
            continue
        else:
            print("waveform downloaded:", netcode, stacode, loc, label)

        # write SAC (first trace) and populate SAC header with station metadata
        if format.lower() == "sac":
            fname = f"{netcode}.{stacode}.{loc}.{label}.{starttime.isoformat()}_{endtime.isoformat()}.sac"
            path = os.path.join(outdir, fname)
            tr0 = tr[0]
            if len(tr) > 1:
                print(f"warning: {len(tr)} segments (gaps); SAC output keeps only the first")
            # ensure SAC header dict exists
            if not hasattr(tr0.stats, "sac") or tr0.stats.sac is None:
                    tr0.stats.sac = {}
            sac = tr0.stats.sac
            # station metadata
            sac["stla"] = inv[staname]["latitude"]
            sac["stlo"] = inv[staname]["longitude"]
            sac["stel"] = inv[staname]["elevation"]
            sac["knetwk"] = netcode
            sac["kstnm"] = stacode
            sac["kcmpnm"] = label
            sac["khole"] = loc or ""
            if theta is not None:
                sac["cmpaz"] = theta
                sac["cmpinc"] = 90.0
            tr0.write(path, format="SAC")
            print("SAVED:", path)
        else:
            # mseed: Combine stream into one file per channel/time
            fname = f"{netcode}.{stacode}.{loc}.{label}.{starttime.isoformat()}_{endtime.isoformat()}.mseed"
            path = os.path.join(outdir, fname)
            tr.write(path, format="MSEED")
            print("SAVED:", path)

if __name__ == "__main__":
    _cli()