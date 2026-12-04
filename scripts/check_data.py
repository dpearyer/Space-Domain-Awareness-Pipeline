from sda import data
recs = []
for g in ["stations", "cosmos-2251-debris", "iridium-33-debris"]:
    recs += data.fetch_gp(g)
sats = data.load_omm(recs)
print(len(sats), sats[0][0])   # several hundred objects; first is usually ISS (ZARYA)

#Later runs read those files instead of downloading again; pass force=True to fetch_gp to get fresh data.
#run with: python scripts\check_data.py