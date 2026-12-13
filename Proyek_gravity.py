import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

# ==============================================================================
# 1. KONFIGURASI & METADATA SURVEI
# ==============================================================================
FILE_INPUT = "Pengolahan data Metgrav.csv"
FILE_ELEVASI_OPSIONAL = "data_elevasi.csv"  # Opsional: CSV berisi kolom [Nama Titik, Elevasi_m]
FILE_DEM_OPSIONAL = "dem_grid.csv"          # Opsional: CSV berisi kolom [x, y, z] dalam UTM (m)

UTM_ZONE = 49                 # Sesuaikan zona UTM (misal: 48, 49, atau 50)
HEMISPHERE = "S"              # 'S' untuk Lintang Selatan, 'N' untuk Lintang Utara
RHO_BOUGUER = 2.67            # Densitas rata-rata batuan (g/cm^3)
G_GRADIENT_FA = 0.3086        # Gradien Free-Air (mGal/m)
G_CONST_BOUGUER = 0.04193     # Konstanta Bouguer 2 * pi * G * 10^5 (mGal / (g/cm^3 * m))


# ==============================================================================
# 2. KONVERSI KOORDINAT UTM (WGS84) KE GEOGRAFIS (LINTANG & BUJUR)
# ==============================================================================
def utm_to_latlon(easting, northing, zone_number=49, hemisphere="S"):
    """Mengonversi koordinat UTM (meter) ke Lintang dan Bujur (derajat desimal)."""
    a = 6378137.0
    e2 = 0.00669437999014
    e_prime2 = e2 / (1.0 - e2)
    k0 = 0.9996

    x = np.asarray(easting, dtype=float) - 500000.0
    y = np.asarray(northing, dtype=float)
    if hemisphere.upper() == "S":
        y = y - 10000000.0

    m = y / k0
    mu = m / (a * (1 - e2 / 4 - 3 * e2**2 / 64 - 5 * e2**3 / 256))

    e1 = (1 - np.sqrt(1 - e2)) / (1 + np.sqrt(1 - e2))
    j1 = 3 * e1 / 2 - 27 * e1**3 / 32
    j2 = 21 * e1**2 / 16 - 55 * e1**4 / 32
    j3 = 151 * e1**3 / 96
    j4 = 1097 * e1**4 / 512

    fp = (
        mu
        + j1 * np.sin(2 * mu)
        + j2 * np.sin(4 * mu)
        + j3 * np.sin(6 * mu)
        + j4 * np.sin(8 * mu)
    )

    c1 = e_prime2 * np.cos(fp) ** 2
    t1 = np.tan(fp) ** 2
    r1 = a * (1 - e2) / ((1 - e2 * np.sin(fp) ** 2) ** 1.5)
    n1 = a / np.sqrt(1 - e2 * np.sin(fp) ** 2)
    d = x / (n1 * k0)

    q1 = n1 * np.tan(fp) / r1
    q2 = d**2 / 2.0
    q3 = (5 + 3 * t1 + 10 * c1 - 4 * c1**2 - 9 * e_prime2) * (d**4 / 24.0)
    q4 = (61 + 90 * t1 + 298 * c1 + 45 * t1**2 - 252 * e_prime2 - 3 * c1**2) * (d**6 / 720.0)
    lat = fp - q1 * (q2 - q3 + q4)

    q5 = d
    q6 = (1 + 2 * t1 + c1) * (d**3 / 6.0)
    q7 = (5 - 2 * c1 + 28 * t1 - 3 * c1**2 + 8 * e_prime2 + 24 * t1**2) * (d**5 / 120.0)
    lon0 = np.radians((zone_number - 1) * 6 - 180 + 3)
    lon = lon0 + (q5 - q6 + q7) / np.cos(fp)

    return np.degrees(lat), np.degrees(lon)
def latlon_to_utm(lat_deg, lon_deg, zone_number=49, hemisphere="S"):
    """Mengonversi koordinat Geografis (derajat) ke UTM (meter)."""
    a = 6378137.0
    e2 = 0.00669437999014
    e_prime2 = e2 / (1.0 - e2)
    k0 = 0.9996

    lat = np.radians(np.asarray(lat_deg, dtype=float))
    lon = np.radians(np.asarray(lon_deg, dtype=float))
    lon0 = np.radians((zone_number - 1) * 6 - 180 + 3)

    N = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    T = np.tan(lat) ** 2
    C = e_prime2 * np.cos(lat) ** 2
    A = np.cos(lat) * (lon - lon0)
    M = a * (
        (1 - e2 / 4 - 3 * e2**2 / 64 - 5 * e2**3 / 256) * lat
        - (3 * e2 / 8 + 3 * e2**2 / 32 + 45 * e2**3 / 1024) * np.sin(2 * lat)
        + (15 * e2**2 / 256 + 45 * e2**3 / 1024) * np.sin(4 * lat)
        - (35 * e2**3 / 3072) * np.sin(6 * lat)
    )

    easting = 500000.0 + k0 * N * (
        A
        + (1 - T + C) * A**3 / 6.0
        + (5 - 18 * T + T**2 + 72 * C - 58 * e_prime2) * A**5 / 120.0
    )
    northing = k0 * (
        M
        + N * np.tan(lat) * (
            A**2 / 2.0
            + (5 - T + 9 * C + 4 * C**2) * A**4 / 24.0
            + (61 - 58 * T + T**2 + 600 * C - 330 * e_prime2) * A**6 / 720.0
        )
    )
    if hemisphere.upper() == "S":
        northing += 10000000.0
    return easting, northing


# ==============================================================================
# 3. FUNGSI KOREKSI GEOFISIKA GRAVITY
# ==============================================================================
def hitung_g_teoritis_grs80(lat_deg):
    """Menghitung gravitasi normal teoritis IGF 1980 / GRS80 (mGal)."""
    phi = np.radians(lat_deg)
    sin2 = np.sin(phi) ** 2
    sin4 = sin2**2
    return 978032.67715 * (1.0 + 0.0052790414 * sin2 + 0.0000232718 * sin4)


def baca_dan_normalisasi_dem(filepath, utm_zone=49, hemisphere="S"):
    """Membaca file DEM dari berbagai format (CSV/TXT/XYZ, koma/titik koma/spasi, UTM/LatLon)."""
    with open(filepath, "r", encoding="utf-8-sig", errors="replace") as f:
        sample = f.read(4096)

    first_line = sample.splitlines()[0] if sample.splitlines() else ""
    if ";" in first_line:
        sep = ";"
    elif "," in first_line:
        sep = ","
    elif "\t" in first_line:
        sep = "\t"
    else:
        sep = r"\s+"

    # Cek apakah baris pertama adalah teks header atau langsung angka XYZ
    tokens = [t.strip() for t in first_line.replace(";", ",").replace("\t", ",").split(",") if t.strip()]
    if len(tokens) == 1 and sep == r"\s+":
        tokens = first_line.split()
    try:
        [float(t) for t in tokens[:3]]
        has_header = False
    except ValueError:
        has_header = True

    if has_header:
        dem_raw = pd.read_csv(filepath, sep=sep, engine="python", encoding="utf-8-sig")
    else:
        dem_raw = pd.read_csv(filepath, sep=sep, header=None, engine="python", encoding="utf-8-sig")
        dem_raw.columns = ["x", "y", "z"] + [f"col_{i}" for i in range(3, dem_raw.shape[1])]

    dem_raw.columns = [str(c).strip() for c in dem_raw.columns]
    cols_lower = {c.lower(): c for c in dem_raw.columns}

    x_keys = ["x", "easting", "easthing", "point_x", "lon", "longitude", "bujur", "e"]
    y_keys = ["y", "northing", "point_y", "lat", "latitude", "lintang", "n"]
    z_keys = ["z", "elev", "elevasi", "elevation", "dem", "height", "tinggi", "h", "grid_code", "value", "band_1"]

    col_x = next((cols_lower[k] for k in x_keys if k in cols_lower), None)
    col_y = next((cols_lower[k] for k in y_keys if k in cols_lower), None)
    col_z = next((cols_lower[k] for k in z_keys if k in cols_lower), None)

    if col_x is None or col_y is None or col_z is None:
        num_cols = [c for c in dem_raw.columns if pd.to_numeric(dem_raw[c], errors="coerce").notna().mean() > 0.8]
        if len(num_cols) >= 3:
            col_x, col_y, col_z = num_cols[0], num_cols[1], num_cols[2]
        else:
            raise ValueError(f"Kolom X, Y, Z tidak ditemukan di DEM. Kolom terbaca: {list(dem_raw.columns)}")

    dem_clean = pd.DataFrame({
        "x": pd.to_numeric(dem_raw[col_x], errors="coerce"),
        "y": pd.to_numeric(dem_raw[col_y], errors="coerce"),
        "z": pd.to_numeric(dem_raw[col_z], errors="coerce"),
    }).dropna()

    # Konversi otomatis ke UTM jika DEM masih memakai koordinat derajat (Lon/Lat)
    if dem_clean["x"].abs().max() <= 180.0 and dem_clean["y"].abs().max() <= 90.0:
        print("[INFO] Koordinat DEM terdeteksi dalam derajat (Lon/Lat) -> dikonversi ke UTM.")
        e_utm, n_utm = latlon_to_utm(dem_clean["y"].values, dem_clean["x"].values, utm_zone, hemisphere)
        dem_clean["x"] = e_utm
        dem_clean["y"] = n_utm

    print(f"[INFO] DEM terbaca ({len(dem_clean)} titik) dari kolom: {col_x}, {col_y}, {col_z}")
    return dem_clean


def hitung_koreksi_terrain_dem(x_sta, y_sta, z_sta, dem_df, rho=2.67, r_max=20000.0):
    """Menghitung Koreksi Terrain (TC) berbasis grid DEM (otomatis menormalisasi format DEM)."""
    source_path = dem_df if isinstance(dem_df, str) else FILE_DEM_OPSIONAL

    if isinstance(dem_df, pd.DataFrame) and dem_df.shape[1] >= 3:
        dem_raw = dem_df.copy()
    else:
        with open(source_path, "rb") as fb:
            head_bytes = fb.read(4)

        if head_bytes[:2] == b"PK":
            dem_raw = pd.read_excel(source_path)
        else:
            with open(source_path, "r", encoding="utf-8-sig", errors="replace") as f:
                lines = [ln.strip() for ln in f.readlines() if ln.strip()]

            first_upper = lines[0].upper()
            # 1. Format Esri ASCII Grid (.asc)
            if first_upper.startswith("NCOLS"):
                meta, grid_start = {}, 0
                for idx, ln in enumerate(lines[:10]):
                    parts = ln.split()
                    if len(parts) == 2 and parts[0].lower() in {
                        "ncols", "nrows", "xllcorner", "yllcorner",
                        "xllcenter", "yllcenter", "cellsize", "nodata_value"
                    }:
                        meta[parts[0].lower()] = float(parts[1])
                        grid_start = idx + 1
                    else:
                        break
                ncols, nrows, cs = int(meta["ncols"]), int(meta["nrows"]), meta["cellsize"]
                nodata = meta.get("nodata_value", -9999.0)
                x0 = meta["xllcenter"] if "xllcenter" in meta else meta["xllcorner"] + 0.5 * cs
                y0 = meta["yllcenter"] if "yllcenter" in meta else meta["yllcorner"] + 0.5 * cs
                z_grid = np.fromstring(" ".join(lines[grid_start:]), sep=" ").reshape((nrows, ncols))
                xs = x0 + np.arange(ncols) * cs
                ys = y0 + (nrows - 1 - np.arange(nrows)) * cs
                XX, YY = np.meshgrid(xs, ys)
                mask = np.isfinite(z_grid) & (z_grid != nodata)
                dem_raw = pd.DataFrame({"x": XX[mask], "y": YY[mask], "z": z_grid[mask]})

            # 2. Format Surfer DSAA ASCII Grid (.grd)
            elif first_upper == "DSAA":
                nx, ny = map(int, lines[1].split())
                xmin, xmax = map(float, lines[2].split())
                ymin, ymax = map(float, lines[3].split())
                z_grid = np.fromstring(" ".join(lines[5:]), sep=" ").reshape((ny, nx))
                XX, YY = np.meshgrid(np.linspace(xmin, xmax, nx), np.linspace(ymin, ymax, ny))
                mask = np.isfinite(z_grid) & (z_grid < 1.7e38)
                dem_raw = pd.DataFrame({"x": XX[mask], "y": YY[mask], "z": z_grid[mask]})

            # 3. Format Tabular CSV / TXT / XYZ (koma, titik koma, tab, atau spasi)
            else:
                first_line = lines[0]
                sep = ";" if ";" in first_line else ("," if "," in first_line else ("\t" if "\t" in first_line else r"\s+"))
                tokens = [t.strip() for t in first_line.replace(";", ",").replace("\t", ",").split(",") if t.strip()]
                if len(tokens) == 1 and sep == r"\s+":
                    tokens = first_line.split()
                try:
                    [float(t) for t in tokens[:3]]
                    has_header = False
                except ValueError:
                    has_header = True

                if has_header:
                    dem_raw = pd.read_csv(source_path, sep=sep, engine="python", encoding="utf-8-sig")
                else:
                    dem_raw = pd.read_csv(source_path, sep=sep, header=None, engine="python", encoding="utf-8-sig")
                    dem_raw.columns = ["x", "y", "z"] + [f"col_{i}" for i in range(3, dem_raw.shape[1])]

    # Deteksi nama kolom X, Y, Z secara otomatis
    dem_raw.columns = [str(c).strip() for c in dem_raw.columns]
    cols_lower = {c.lower(): c for c in dem_raw.columns}

    x_keys = ["x", "easting", "easthing", "point_x", "lon", "longitude", "bujur", "e"]
    y_keys = ["y", "northing", "point_y", "lat", "latitude", "lintang", "n"]
    z_keys = ["z", "elev", "elevasi", "elevation", "dem", "height", "tinggi", "h", "grid_code", "value", "band_1"]

    col_x = next((cols_lower[k] for k in x_keys if k in cols_lower), None)
    col_y = next((cols_lower[k] for k in y_keys if k in cols_lower), None)
    col_z = next((cols_lower[k] for k in z_keys if k in cols_lower), None)

    if col_x is None or col_y is None or col_z is None:
        num_cols = [c for c in dem_raw.columns if pd.to_numeric(dem_raw[c], errors="coerce").notna().mean() > 0.8]
        if len(num_cols) >= 3:
            col_x, col_y, col_z = num_cols[0], num_cols[1], num_cols[2]
        else:
            raise ValueError(f"Kolom X, Y, Z tidak ditemukan di DEM. Kolom terbaca: {list(dem_raw.columns)}")

    xd = pd.to_numeric(dem_raw[col_x], errors="coerce").values
    yd = pd.to_numeric(dem_raw[col_y], errors="coerce").values
    zd = pd.to_numeric(dem_raw[col_z], errors="coerce").values
    valid = np.isfinite(xd) & np.isfinite(yd) & np.isfinite(zd)
    xd, yd, zd = xd[valid], yd[valid], zd[valid]

    # Konversi otomatis ke UTM jika DEM masih dalam derajat geografis (Lon/Lat)
    if np.max(np.abs(xd)) <= 180.0 and np.max(np.abs(yd)) <= 90.0:
        xd, yd = latlon_to_utm(yd, xd, UTM_ZONE, HEMISPHERE)

    G = 6.67430e-11
    rho_kg = rho * 1000.0
    ux = np.sort(np.unique(xd))
    uy = np.sort(np.unique(yd))
    dx = np.median(np.diff(ux)) if len(ux) > 1 else 30.0
    dy = np.median(np.diff(uy)) if len(uy) > 1 else 30.0
    area = dx * dy

    tc_hasil = []
    for xs, ys, zs in zip(x_sta, y_sta, z_sta):
        dist = np.sqrt((xd - xs) ** 2 + (yd - ys) ** 2)
        mask = (dist > dx * 0.5) & (dist <= r_max)
        r = dist[mask]
        dz = np.abs(zd[mask] - zs)
        dg_prism = G * rho_kg * area * (1.0 - r / np.sqrt(r**2 + dz**2))
        tc_hasil.append(np.sum(dg_prism) * 1e5)

    return np.array(tc_hasil)
# ==============================================================================
# 4. PEMBACAAN FILE CSV & REDUKSI TIDAL, TINGGI ALAT, DAN DRIFT
# ==============================================================================
def proses_data_gravity():
    # Deteksi otomatis pemisah ';' atau ',' dan bersihkan BOM UTF-8
    with open(FILE_INPUT, "r", encoding="utf-8-sig", errors="replace") as f:
        sample = f.read(2048)
    sep = ";" if sample.count(";") >= sample.count(",") else ","

    raw = pd.read_csv(FILE_INPUT, sep=sep, header=None, encoding="utf-8-sig")

    # 1. Deteksi tabel kalibrasi (CR, VIM, FFI) & g0 mutlak secara dinamis
    cal_idx = next(
        i for i in range(min(10, len(raw)))
        if "VIM" in " ".join(raw.iloc[i].dropna().astype(str))
    )
    cal_table = raw.iloc[cal_idx + 1 : cal_idx + 4, 0:3].astype(float)
    cal_table.columns = ["CR", "VIM", "FFI"]
    g0_abs = float(raw.iloc[cal_idx + 1, 3])

    # 2. Deteksi baris header 'Nama Titik' secara dinamis & bersihkan spasi nama kolom
    hdr_idx = next(
        i for i in range(len(raw))
        if "nama titik" in str(raw.iloc[i, 0]).strip().lower()
    )

    valid_cols, clean_names = [], []
    for idx, h in enumerate(raw.iloc[hdr_idx].tolist()):
        if pd.notna(h) and str(h).strip() != "":
            valid_cols.append(idx)
            clean_names.append(str(h).strip())

    # Lewati baris satuan (GMT+7 / mGal) jika ada tepat di bawah header
    data_start = hdr_idx + 1
    if any(k in " ".join(raw.iloc[data_start].dropna().astype(str)) for k in ["GMT", "mGal"]):
        data_start += 1

    df_raw = raw.iloc[data_start:, valid_cols].copy()
    df_raw.columns = clean_names
    df_raw = df_raw.reset_index(drop=True)

    # Isi nama titik ke bawah & deteksi hari pengukuran otomatis setiap 'Base awal'
    df_raw["Nama Titik"] = df_raw["Nama Titik"].ffill().astype(str).str.strip()
    is_base_awal = df_raw["Nama Titik"].str.contains("Base awal", case=False, na=False)
    is_new_station = df_raw["Nama Titik"] != df_raw["Nama Titik"].shift(1)
    df_raw["Hari"] = (is_base_awal & is_new_station).cumsum().clip(lower=1)

    # Konversi hanya kolom input yang dibutuhkan
    num_cols = ["Easthing (x)", "Northing (y)", "Skala Bacaan", "Tinggi Alat", "Koreksi Pasut"]
    for col in num_cols:
        if col in df_raw.columns:
            df_raw[col] = pd.to_numeric(df_raw[col], errors="coerce")

    def parse_jam(w_str):
        parts = str(w_str).strip().split(":")
        if len(parts) == 3:
            return int(parts[0]) + int(parts[1]) / 60.0 + int(parts[2]) / 3600.0
        return np.nan

    df_raw["Jam_Desimal"] = df_raw["Waktu"].apply(parse_jam)

    def cr_to_mgal(cr):
        if cr < 1700:
            r = cal_table.iloc[0]
        elif cr < 1800:
            r = cal_table.iloc[1]
        else:
            r = cal_table.iloc[2]
        return r["VIM"] + (cr - r["CR"]) * r["FFI"]

    df_raw["g_ukur"] = df_raw["Skala Bacaan"].apply(cr_to_mgal)

    if "Koreksi Pasut" in df_raw.columns and df_raw["Koreksi Pasut"].notna().any():
        df_raw["g_tide"] = df_raw["Koreksi Pasut"].fillna(0.0)
    else:
        print("[INFO] Kolom Koreksi Pasut tidak ditemukan, menggunakan nilai 0.0 mGal.")
        df_raw["g_tide"] = 0.0

    df_raw["g_ta_corr"] = G_GRADIENT_FA * df_raw["Tinggi Alat"]
    df_raw["g_corr_tide_ta"] = df_raw["g_ukur"] - df_raw["g_tide"] + df_raw["g_ta_corr"]

    df_sta = (
        df_raw.groupby(["Hari", "Nama Titik"], sort=False)
        .agg(
            {
                "Easthing (x)": "first",
                "Northing (y)": "first",
                "Jam_Desimal": "mean",
                "Tinggi Alat": "mean",
                "g_corr_tide_ta": "mean",
            }
        )
        .reset_index()
    )

    df_sta.loc[df_sta["Easthing (x)"] > 1e7, "Easthing (x)"] /= 1e4
    df_sta.loc[df_sta["Northing (y)"] > 1e7, "Northing (y)"] /= 10.0

    df_sta["Koreksi_Drift"] = 0.0
    df_sta["g_Obs"] = np.nan

    for hari, grp in df_sta.groupby("Hari"):
        base_awal = grp[grp["Nama Titik"].str.contains("Base awal", case=False)].iloc[0]
        base_akhir = grp[grp["Nama Titik"].str.contains("Base akhir", case=False)].iloc[0]

        dt_total = base_akhir["Jam_Desimal"] - base_awal["Jam_Desimal"]
        dg_total = base_akhir["g_corr_tide_ta"] - base_awal["g_corr_tide_ta"]
        drift_rate = dg_total / dt_total

        idx = grp.index
        dt_sta = df_sta.loc[idx, "Jam_Desimal"] - base_awal["Jam_Desimal"]
        df_sta.loc[idx, "Koreksi_Drift"] = drift_rate * dt_sta
        g_corr_drift = df_sta.loc[idx, "g_corr_tide_ta"] - df_sta.loc[idx, "Koreksi_Drift"]

        delta_g = g_corr_drift - base_awal["g_corr_tide_ta"]
        df_sta.loc[idx, "g_Obs"] = g0_abs + delta_g

    # Penanganan Elevasi, Lintang, Free-Air, Bouguer, Terrain, & CBA
    elev_cols = [c for c in df_raw.columns if "elev" in str(c).lower() or str(c).strip().lower() in ["z", "h"]]
    if elev_cols:
        df_sta["Elevasi_m"] = pd.to_numeric(
            df_raw.groupby(["Hari", "Nama Titik"], sort=False)[elev_cols[0]].first().values,
            errors="coerce",
        )
        pakai_elevasi_simulasi = False
    else:
        try:
            df_elev = pd.read_csv(FILE_ELEVASI_OPSIONAL)
            df_sta = df_sta.merge(df_elev[["Nama Titik", "Elevasi_m"]], on="Nama Titik", how="left")
            pakai_elevasi_simulasi = False
        except FileNotFoundError:
            print(
                "[PERINGATAN] Kolom elevasi tidak ditemukan di CSV maupun 'data_elevasi.csv'.\n"
                "             Menggunakan simulasi elevasi contoh agar peta tetap terbentuk."
            )
            np.random.seed(42)
            df_sta["Elevasi_m"] = (
                280.0
                + 0.035 * (df_sta["Northing (y)"] - df_sta["Northing (y)"].min())
                - 0.015 * (df_sta["Easthing (x)"] - df_sta["Easthing (x)"].min())
                + np.random.normal(0, 8.0, len(df_sta))
            )
            pakai_elevasi_simulasi = True

    df_sta["Latitude"], df_sta["Longitude"] = utm_to_latlon(
        df_sta["Easthing (x)"], df_sta["Northing (y)"], UTM_ZONE, HEMISPHERE
    )
    df_sta["g_Teoritis"] = hitung_g_teoritis_grs80(df_sta["Latitude"])

    df_sta["FAC"] = G_GRADIENT_FA * df_sta["Elevasi_m"]
    df_sta["FAA"] = df_sta["g_Obs"] - df_sta["g_Teoritis"] + df_sta["FAC"]

    df_sta["BC"] = G_CONST_BOUGUER * RHO_BOUGUER * df_sta["Elevasi_m"]
    df_sta["SBA"] = df_sta["FAA"] - df_sta["BC"]

    try:
        dem_df = pd.read_csv(FILE_DEM_OPSIONAL)
        df_sta["TC"] = hitung_koreksi_terrain_dem(
            df_sta["Easthing (x)"].values,
            df_sta["Northing (y)"].values,
            df_sta["Elevasi_m"].values,
            dem_df,
            rho=RHO_BOUGUER,
        )
        print("[INFO] Koreksi Terrain berhasil dihitung dari file DEM.")
    except FileNotFoundError:
        print("[INFO] File DEM tidak ditemukan -> Koreksi Terrain (TC) diisi 0.0 mGal (CBA = SBA).")
        df_sta["TC"] = 0.0

    df_sta["CBA"] = df_sta["SBA"] + df_sta["TC"]

    df_sta.to_csv("Hasil_Pengolahan_Gravity.csv", index=False)
    print("\n[SUKSES] Tabel hasil pengolahan disimpan ke 'Hasil_Pengolahan_Gravity.csv'")
    return df_sta, pakai_elevasi_simulasi


# ==============================================================================
# 6. PEMBUATAN PETA KONTUR FREE-AIR & BOUGUER ANOMALY
# ==============================================================================
def buat_peta_kontur(df_plot, kolom, judul, file_output, cmap="jet", catatan=""):
    x = df_plot["Easthing (x)"].values
    y = df_plot["Northing (y)"].values
    z = df_plot[kolom].values
    labels = df_plot["Nama Titik"].values

    pad_x = (x.max() - x.min()) * 0.15
    pad_y = (y.max() - y.min()) * 0.10
    xi = np.linspace(x.min() - pad_x, x.max() + pad_x, 250)
    yi = np.linspace(y.min() - pad_y, y.max() + pad_y, 250)
    XI, YI = np.meshgrid(xi, yi)

    zi_cubic = griddata((x, y), z, (XI, YI), method="cubic")
    zi_linear = griddata((x, y), z, (XI, YI), method="linear")
    ZI = np.where(np.isnan(zi_cubic), zi_linear, zi_cubic)

    fig, ax = plt.subplots(figsize=(10.5, 8.2), dpi=300)
    cf = ax.contourf(XI, YI, ZI, levels=20, cmap=cmap, alpha=0.9)
    cs = ax.contour(XI, YI, ZI, levels=12, colors="black", linewidths=0.6, alpha=0.75)
    ax.clabel(cs, inline=True, fontsize=8, fmt="%.1f")

    ax.scatter(x, y, c="black", s=28, zorder=5, edgecolors="white", linewidth=0.7, label="Stasiun Gravity")
    for i, txt in enumerate(labels):
        if "Base akhir" not in txt:
            offset_x = -45 if x[i] > x.mean() + 1800 else 5
            ax.annotate(
                txt,
                (x[i], y[i]),
                xytext=(offset_x, 4),
                textcoords="offset points",
                fontsize=7,
                fontweight="bold",
                color="#111111",
            )

    cbar = fig.colorbar(cf, ax=ax, shrink=0.82, pad=0.03)
    cbar.set_label("Anomali Gravitasi (mGal)", fontsize=10, fontweight="bold")

    ax.set_title(judul, fontsize=13, fontweight="bold", pad=16)
    if catatan:
        ax.text(0.5, 1.012, catatan, transform=ax.transAxes, ha="center", fontsize=8.5, color="#444444")
    ax.set_xlabel(f"Easting X (m) - UTM Zone {UTM_ZONE}{HEMISPHERE}", fontsize=10, fontweight="bold")
    ax.set_ylabel(f"Northing Y (m) - UTM Zone {UTM_ZONE}{HEMISPHERE}", fontsize=10, fontweight="bold")
    ax.set_xlim(x.min() - pad_x, x.max() + pad_x)
    ax.set_ylim(y.min() - pad_y, y.max() + pad_y)
    ax.ticklabel_format(style="plain", useOffset=False)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.set_aspect("equal", adjustable="box")
    ax.legend(loc="lower right", frameon=True, fontsize=9)

    plt.tight_layout()
    plt.savefig(file_output, dpi=300)
    plt.close(fig)
    print(f"[SUKSES] Peta tersimpan ke '{file_output}'")


if __name__ == "__main__":
    df_hasil, is_dummy = proses_data_gravity()
    sub = (
        "Catatan: Menggunakan simulasi elevasi contoh (ganti dengan data elevasi GPS/DEM)"
        if is_dummy
        else f"Densitas Bouguer = {RHO_BOUGUER} g/cm³ | Datum WGS84 UTM {UTM_ZONE}{HEMISPHERE}"
    )

    buat_peta_kontur(
        df_hasil,
        kolom="FAA",
        judul="Peta Free-Air Anomaly (FAA)",
        file_output="Peta_Free_Air_Anomaly.png",
        cmap="RdYlBu_r",
        catatan=sub,
    )
    buat_peta_kontur(
        df_hasil,
        kolom="CBA",
        judul="Peta Bouguer Anomaly (SBA / CBA)",
        file_output="Peta_Bouguer_Anomaly.png",
        cmap="jet",
        catatan=sub,
    )