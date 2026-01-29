import os
import json
from pathlib import Path

def getObserv(filename):
  with open(filename, 'r') as f:
    lines = f.readlines()

  observs = []
  for line in lines:
    ztot, ntot, atot, \
    zr  , nr  , ar  , \
    xcmn, ycmn, zcmn, \
    xcmp, ycmp, zcmp, \
    q10n, q10p, q10t, \
    q20n, q20p, q20t, \
    q30n, q30p, q30t, \
    q40n, q40p, q40t, \
    r2n , r2p , r2t , \
    vcoul, vcoulll, vcoulrr, vcoullr, \
    logp = line.split(' ')

    observ = {
      "part": {
        "n": ntot,
        "p": ztot,
        "t": atot,
      },

      "cm": {
        "n": {
          "x": xcmn,
          "y": ycmn,
          "z": zcmn,
        },
        "p": {
          "x": xcmp,
          "y": ycmp,
          "z": zcmp,
        },
      },

      "r": {
        "n": nr,
        "p": zr,
        "t": ar,
      },

      "q10": {
        "n": q10n,
        "p": q10p,
        "t": q10t,
      },
      "q20": {
        "n": q20n,
        "p": q20p,
        "t": q20t,
      },
      "q30": {
        "n": q30n,
        "p": q30p,
        "t": q30t,
      },
      "q40": {
        "n": q40n,
        "p": q40p,
        "t": q40t,
      },

      "r2": {
        "n": r2n,
        "p": r2p,
        "t": r2t,
      },

      "vcoul": {
        "t": vcoul,
        "ll": vcoulll,
        "rr": vcoulrr,
        "lr": vcoullr,
      },

      "logp": logp

    }
    observs.append(observ)

  return observs


HFB3POINTS = os.environ['HFB3POINTS']
OUTPUTDIR = os.environ['NUCLEOSCOPE_OUTPUTDIR']

print(f"📁 Input {HFB3POINTS}")
print(f"📁 Output {OUTPUTDIR}")

# For all files get the list of observables
print(f"⚙️ Processing")
data = {}
for f in Path(HFB3POINTS).glob('*.msg.gz'):
  name = f.name.removesuffix('.msg.gz')
  data[name] = getObserv(name)
  print(f"  Processed {name}")

# Write the data
print(f"✏️ Saving data")
with open('data.json', 'w') as f:
  json.dump(data, f)
