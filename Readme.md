# Pengolahan Data Gravity (Survei Gaya Berat Darat)

Dokumentasi dan skrip Python untuk mereduksi data pengukuran gaya berat (*gravity*) dari pembacaan lapangan hingga menghasilkan tabel anomali lengkap dan peta kontur **Free-Air Anomaly (FAA)** serta **Complete Bouguer Anomaly (CBA)**.

---

## 1. Struktur Folder Proyek

Pastikan semua file berada dalam satu direktori kerja yang sama 

```text
metgrav/
├── Pengolahan data Metgrav.csv    # Data utama pengukuran lapangan (Wajib)
├── Proyek_gravity.py              # Skrip utama pengolahan & pemetaan (Wajib)
├── README.md                      # Panduan penggunaan ini
├── data_elevasi.csv               # Elevasi riil per stasiun (Opsional, disarankan)
├── dem_grid.csv                   # Grid DEM untuk koreksi terrain (Opsional)
│
├── Hasil_Pengolahan_Gravity.csv   # [Output] Tabel hasil semua tahapan koreksi
├── Peta_Free_Air_Anomaly.png      # [Output] Peta kontur Free-Air Anomaly (FAA)
└── Peta_Bouguer_Anomaly.png       # [Output] Peta kontur Bouguer Anomaly (SBA/CBA)
```

---

## 2. Urutan Koreksi, Rumus, Asumsi, dan Satuan

Reduksi data gaya berat dilakukan secara berurutan agar nilai akhir hanya merepresentasikan variasi kontras densitas batuan di bawah permukaan:

| Urutan | Tahap / Koreksi | Rumus Matematis | Satuan | Asumsi Utama |
| :--- | :--- | :--- | :--- | :--- |
| **1** | **Konversi Skala Bacaan ($g_{\text{ukur}}$)** | $g_{\text{ukur}} = \text{VIM} + (\text{CR} - \text{CR}_0)\cdot \text{FFI}$ | $\text{mGal}$ | Faktor kalibrasi pegas gravimeter bersifat linier pada rentang pembacaan (*Counter Reading*). |
| **2** | **Koreksi Pasang Surut / Tidal ($g_{\text{tide}}$)** | $g_1 = g_{\text{ukur}} - g_{\text{tide}}$ | $\text{mGal}$ | Pengaruh gaya tarik gravitasi Bulan–Matahari bersifat periodik terhadap waktu pengamatan. |
| **3** | **Koreksi Tinggi Alat ($g_{\text{TA}}$)** | $g_2 = g_1 + 0.3086\,h_{\text{alat}}$ | $\text{mGal}$ | Tinggi sensor di atas patok ukur ($h_{\text{alat}}$ dalam meter) direduksi ke elevasi patok memakai gradien udara bebas. |
| **4** | **Koreksi Apungan / Drift ($g_{\text{drift}}$)** | $g_{\text{drift}}(t) = \dfrac{g_{\text{base,akhir}} - g_{\text{base,awal}}}{t_{\text{akhir}} - t_{\text{awal}}}(t - t_{\text{awal}})$ | $\text{mGal}$ | Kelelahan elastis pegas dan perubahan suhu harian diasumsikan berubah secara **linier** selama satu *loop* harian. |
| **5** | **Gravitasi Observasi ($g_{\text{obs}}$)** | $g_{\text{obs}} = g_0 + (g_{\text{corr,sta}} - g_{\text{base,awal}})$ | $\text{mGal}$ | Pembacaan relatif diikatkan ke nilai gravitasi absolut titik ikat ($g_0$). |
| **6** | **Koreksi Lintang / Gravitasi Normal ($g_n$)** | $g_n(\phi) = 978032.67715(1 + 0.0052790414\sin^2\phi + 0.0000232718\sin^4\phi)$ | $\text{mGal}$ | Bumi dimodelkan sebagai ellipsoid referensi **GRS80 / IGF 1980** yang berotasi dan pepat di kutub ($\phi$ = lintang geografis). |
| **7** | **Free-Air Correction ($\text{FAC}$) & Anomaly ($\text{FAA}$)** | $\text{FAC} = 0.3086\,h$<br>$\text{FAA} = g_{\text{obs}} - g_n(\phi) + \text{FAC}$ | $\text{mGal}$ | Penurunan percepatan gravitasi terhadap ketinggian $h$ di atas geoid/MSL hanya memperhitungkan jarak vertikal (tanpa massa batuan di antaranya). |
| **8** | **Bouguer Correction ($\text{BC}$) & Simple Bouguer ($\text{SBA}$)** | $\text{BC} = 2\pi G\rho h \approx 0.04193\,\rho\,h$<br>$\text{SBA} = \text{FAA} - \text{BC}$ | $\text{mGal}$ | Massa batuan antara datum ($h=0$) dan stasiun ($h$) dimodelkan sebagai lempeng datar tak hingga (*infinite slab*) berdensitas homogen $\rho$ ($\text{g/cm}^3$). |
| **9** | **Terrain Correction ($\text{TC}$) & Complete Bouguer ($\text{CBA}$)** | $\text{TC} = \sum G\rho\,\Delta A\left(1 - \dfrac{r}{\sqrt{r^2 + \Delta z^2}}\right)$<br>$\text{CBA} = \text{SBA} + \text{TC}$ | $\text{mGal}$ | Topografi nyata tidak datar; bukit ($\Delta z > 0$) maupun lembah ($\Delta z < 0$) mengurangi tarikan vertikal ke bawah sehingga $\text{TC}$ **selalu positif**. |

---

## 3. Metadata dan Format Input yang Dibutuhkan

### A. Parameter Konfigurasi di `Proyek_gravity.py`
Sesuaikan konstanta pada bagian atas skrip sebelum menjalankan pengolahan:
* `UTM_ZONE` & `HEMISPHERE`: Zona proyeksi koordinat lapangan (default: `49` dan `'S'` untuk wilayah selatan khatulistiwa seperti Jawa Timur).
* `RHO_BOUGUER`: Densitas rata-rata batuan kerak ($\text{g/cm}^3$, default: `2.67` $\text{g/cm}^3$ atau sesuaikan hasil metode Nettleton/Parasnis).

### B. Data Elevasi Stasiun (`data_elevasi.csv` — Disarankan)
Jika file CSV lapangan belum memiliki kolom elevasi, buat file `data_elevasi.csv` dengan pemisah koma (`,`) berisi elevasi hasil pengukuran GPS Geodetik/Differential dalam meter di atas permukaan laut (MSL):

```csv
Nama Titik,Elevasi_m
Base awal day 1,245.50
GR 56,251.20
GR 59,248.85
```
*(Catatan: Jika `data_elevasi.csv` tidak tersedia, skrip otomatis menggunakan elevasi simulasi agar peta tetap ter-render sebagai pratinjau.)*

### C. Data DEM untuk Koreksi Terrain (`dem_grid.csv` — Opsional)
Untuk menghitung **Terrain Correction ($\text{TC}$)** dan **Complete Bouguer Anomaly ($\text{CBA}$)** secara penuh, sediakan potongan grid DEM (misalnya DEMNAS atau SRTM) dalam koordinat UTM meter yang sama:

```csv
x,y,z
712000.0,9085000.0,210.4
712030.0,9085000.0,212.1
```
*(Catatan: Jika `dem_grid.csv` tidak tersedia, nilai $\text{TC}$ diisi `0.0 mGal` sehingga $\text{CBA} = \text{SBA}$.)*

---

## 4. Cara Penggunaan di Visual Studio Code (VS Code)

### Langkah 1: Buka Folder Proyek
1. Buka aplikasi **Visual Studio Code**.
2. Klik **File $\rightarrow$ Open Folder...**, lalu pilih folder `metgrav` tempat file CSV dan skrip Python berada.

### Langkah 2: Buka Terminal & Masuk ke Direktori Proyek
Tekan **`Ctrl + ~`** (atau klik menu **Terminal $\rightarrow$ New Terminal**), lalu pastikan posisi terminal berada di dalam folder `metgrav`:

```powershell
cd C:\Users\garil\Downloads\metgrav
```

### Langkah 3: Buat Virtual Environment & Instal Library
Gunakan **Python 3.12** (direkomendasikan karena stabil untuk *library* saintifik di Windows) dan jalankan perintah berikut di terminal:

```powershell
# 1. Buat virtual environment baru
py -3.12 -m venv .venv312

# 2. Aktifkan virtual environment (Windows PowerShell)
.venv312\Scripts\Activate.ps1

# 3. Instal library yang dibutuhkan
pip install numpy pandas scipy matplotlib
```

### Langkah 4: Pilih Interpreter di VS Code
1. Tekan **`Ctrl + Shift + P`** pada keyboard.
2. Ketik **`Python: Select Interpreter`** lalu tekan **Enter**.
3. Pilih opsi yang mengarah ke **`.\.venv312\Scripts\python.exe`**.

### Langkah 5: Jalankan Skrip Pengolahan
Ketik perintah berikut di terminal (atau klik tombol **Run Python File** $\triangleright$ di pojok kanan atas editor):

```powershell
python Proyek_gravity.py
```

Setelah selesai, periksa panel **Explorer** di sisi kiri VS Code untuk melihat tiga file output:
* `Hasil_Pengolahan_Gravity.csv`
* `Peta_Free_Air_Anomaly.png`
* `Peta_Bouguer_Anomaly.png`

---

## 5. Pemecahan Masalah (*Troubleshooting*)

| Pesan Error / Kendala | Penyebab | Solusi |
| :--- | :--- | :--- |
| `ExecutionPolicy` / skrip `.ps1` diblokir | Kebijakan keamanan PowerShell Windows membatasi aktivasi `.venv`. | Jalankan `Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser` di terminal, lalu ulangi aktivasi. |
| `ImportError: DLL load failed while importing _multiarray_umath` | Ketidakcocokan runtime C++ pada Python versi terlalu baru (misal Python 3.14). | Gunakan `.venv312` berbasis **Python 3.12** seperti pada Langkah 3 di atas. |
| `Remove-Item : Access to the path 'python.exe' is denied` | Proses Python lama masih berjalan di latar belakang dan mengunci folder `.venv`. | Jalankan `taskkill /F /IM python.exe` di terminal sebelum menghapus folder `.venv` lama, atau buat folder baru bernama `.venv312`. |
| `[Errno 2] No such file or directory` | Terminal belum berada di folder `metgrav`. | Jalankan `cd C:\Users\garil\Downloads\metgrav` terlebih dahulu sebelum menjalankan skrip. |#   P r o j e c t - B a s e d - L e a r n i n g - G r a v i t y - D a t a - C o r r e c t i o n - a n d - B o u g u e r - A n o m a l y  
 #   P r o j e c t - B a s e d - L e a r n i n g - G r a v i t y - D a t a - C o r r e c t i o n - a n d - B o u g u e r - A n o m a l y  
 #   P r o j e c t - B a s e d - L e a r n i n g - G r a v i t y - D a t a - C o r r e c t i o n - a n d - B o u g u e r - A n o m a l y  
 #   P r o j e c t - B a s e d - L e a r n i n g - G r a v i t y - D a t a - C o r r e c t i o n - a n d - B o u g u e r - A n o m a l y  
 #   P r o j e c t - B a s e d - L e a r n i n g - G r a v i t y - D a t a - C o r r e c t i o n - a n d - B o u g u e r - A n o m a l y  
 