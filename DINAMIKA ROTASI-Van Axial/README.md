# Studi Dinamika Rotasi Motor Induksi WEG — RK4

## Ruang lingkup
Program ini memodelkan respons mekanik rotor motor induksi WEG IE3 1.5 kW saat starting, tanpa beban kipas aktual. Persamaan mekaniknya:

`J dω/dt = T_motor(ω) - Bω`

Persamaan diintegrasikan menggunakan Runge-Kutta orde 4 (RK4).

## Data datasheet yang dipakai
- Produk: WEG IE3, motor induksi tiga fasa sangkar tupai
- Kode produk: 13002622
- Daya keluaran nominal: 1.5 kW
- Kutub: 4
- Frekuensi: 50 Hz
- Tegangan nominal: 230/400 V
- Arus nominal: 5.81/3.34 A
- Kecepatan nominal: 1450 rpm
- Torsi nominal: 9.88 N m
- Locked-rotor torque: 290% torsi nominal
- Breakdown torque: 320% torsi nominal
- Inersia rotor: 0.0066 kg m²
- Efisiensi beban 100%: 85.3%
- Faktor daya beban 100%: 0.76
- Massa motor: sekitar 24.3 kg

Workbook menyebut sumber salinan data motor berasal dari dokumen datasheet yang ditranskripsikan di Scribd; untuk publikasi formal, verifikasi ulang dengan PDF resmi pabrikan.

## Parameter hasil perhitungan
- Kecepatan sinkron = `120 f / jumlah kutub` = 1500 rpm.
- Torsi locked-rotor = `2.90 × 9.88` = 28.652 N m.
- Torsi breakdown = `3.20 × 9.88` = 31.616 N m.

## Asumsi model (bukan datasheet)
1. Kurva torsi-kecepatan diaproksimasi garis lurus melalui (0 rpm, 28.652 N m), (1450 rpm, 9.88 N m), dan (1500 rpm, 0 N m).
2. Kecepatan pada titik breakdown torque tidak tersedia, jadi nilai breakdown torque tidak dimasukkan sebagai titik kurva.
3. Torsi rugi dimodelkan sebagai `T_loss = Bω`, dengan `B = 0.002 N m s/rad` sebagai nilai ilustratif untuk simulasi sensitivitas.
4. Kondisi awal rotor diam; tidak ada torsi beban eksternal/kipas.
5. Langkah waktu 0.001 s dan durasi simulasi 10 s adalah pilihan numerik.
6. Variasi inersia 0.75–1.25 kali dan skala torsi 0.90–1.10 adalah skenario sensitivitas hipotetis, bukan toleransi produk.

## Cara menjalankan
```bash
pip install -r requirements.txt
python main.py
```

Hasil disimpan pada folder `results/` berupa CSV, JSON, ringkasan TXT, dan grafik PNG.

## Batasan interpretasi
Ini adalah model mekanik tereduksi untuk pembelajaran/studi kasus, bukan model elektromagnetik dq penuh. Ia tidak menghitung arus starting, fluks, faktor saturasi, maupun dinamika rangkaian listrik. Karena hanya satu datasheet motor dipakai, hasil tidak boleh disebut simulasi terverifikasi untuk satu unit motor-kipas axial exhaust fan.
