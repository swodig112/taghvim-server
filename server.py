from datetime import datetime
import numpy as np
import csv
import pandas as pd
from flask import Flask
from flask import request
from flask_cors import CORS
from astropy.time import Time, TimeDelta
from constants import *

# Unix epoch in TCB
TCB_EPOCH = Time(0, format="unix", scale="utc").tcb


def unix_to_tcb(unix_seconds):
    utc = Time(unix_seconds, format="unix", scale="utc")
    return (utc.tcb - TCB_EPOCH).to_value("sec")


def tcb_to_time(tcb_seconds):
    return TCB_EPOCH + TimeDelta(tcb_seconds, format="sec")

def tcb_to_unix(tcb_seconds):
    tcb = TCB_EPOCH + TimeDelta(
        tcb_seconds,
        format="sec",
        scale="tcb"
    )
    return tcb.utc.unix

HIST0 = unix_to_tcb(HIST0_UNIX)
app = Flask(__name__)
from werkzeug.middleware.proxy_fix import ProxyFix
app.wsgi_app = ProxyFix(
    app.wsgi_app, x_for=1, x_proto=1, x_host=1, x_prefix=1
)
DF  = np.load("combined.npy", mmap_mode="r")
N_ENTRIES = DF.shape[0]
CORS(app)

@app.route("/", methods=['POST'])
def home():
    # print(request.json)
    # for i in request.form:
        # print(i)
    # return get_data(request.json)
    data = request.json
    time = date_time_to_secs(data)
    # entryid = get_entry_index_by_date(time)
    entryid, entry_tcb, entry_tdb = get_closest_entry(time)
    xyz = np.array(DF[entryid])
    idx = int(data['objectName'])
    r = xyz[idx*6:(idx+1)*6]
    v = r[1::2]
    r = r[0::2]
    re = xyz[2*6:3*6]
    re = re[0::2]
    # r, v = convert_to_metric(r, v)
    if idx != 2:
        alfa, delta = convert_earth(r, re)
    else:
        alfa, delta = None, None
    return {"rightAscension": alfa,
            "declination": delta,
            "position": r.tolist(),
            "velocity": v.tolist(),
            "time": datetime.fromtimestamp(tcb_to_unix(entry_tcb)).strftime("%Y-%m-%d %H:%M:%S")}

def convert_to_metric(r,v):
    r *= AU
    v *= AU / P0
    return r, v

def convert_earth(r, re):
    rl = r - re
    # R  = np.dot(r,r)
    # delta = np.asin(r[2]/R)
    delta = np.atan2(rl[2], np.sqrt(rl[1]**2 + rl[0]**2))
    alfa = np.atan2(rl[1], rl[0])# + 2 * np.pi
    return np.degrees(alfa), np.degrees(delta)

def get_entry_index_by_date(date):
    idx = int((date - HIST0) / (P0*24*3600 / 3000))
    if idx < 0:
        raise ValueError
    return idx

def date_time_to_secs(data):
    date = data['date']
    time = data['time']
    return datetime.strptime(date + ' ' + time, '%Y-%m-%d %H:%M').timestamp()

def get_closest_entry(unix_seconds):
    # if unix_seconds is None:
        # unix_seconds = time.time()

    # Convert desired Earth time to TCB
    desired_tcb = unix_to_tcb(unix_seconds)

    # Find the preceding entry
    lower_idx = get_entry_index_by_date(desired_tcb)

    # Handle edge case
    lower_idx = min(lower_idx, N_ENTRIES - 1)

    # Compare neighbors
    candidates = {
        lower_idx,
        max(0, lower_idx - 1),
        min(N_ENTRIES - 1, lower_idx + 1)
    }
    dt = P0 * 86400 / 3000
    idx = min(
        candidates,
        key=lambda i: abs(HIST0 + i * dt - desired_tcb)
    )

    entry_tcb = HIST0 + idx * dt
    entry_tdb = tcb_to_time(entry_tcb).tdb

    return idx, entry_tcb, entry_tdb
