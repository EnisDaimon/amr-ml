# Oturum devri (handoff)

Tarih: 2026-12-24. Bu dosya yalnızca bu oturumda gerçekten yapılan işi kaydeder.
Ölçülmemiş bir sayı buraya yazılmadı; eksik olan yerler "ölçülmedi" diye işaretli.

## Hedef

İki hedef vardı.

1. **Dördüncü türü bir pozitif kontrol olarak koşmak.** Önceki üç koşu
   (*K. pneumoniae*, *E. coli*, *P. aeruginosa*) mekanizma bulamamıştı ve hiçbir şey
   "mekanizma yoktu" ile "boru hattı mekanizmayı bulamıyor" arasını ayırmıyordu.
   *S. aureus* + oksasilin bu ayrımı yapmak için seçildi: cevabı önceden bilinen bir
   koşu (`mecA`), yani aletin pozitif sonuç üretebildiğini kanıtlayan bir ölçüm.
2. **Beşinci tür (*M. tuberculosis*) için ne gerektiğini planlamak** — yalnızca plan,
   kod değil.

Yan hedefler: ablasyonu tek seferlik bir betik olmaktan çıkarıp boru hattının bir
aşaması yapmak; bulguları yerel Türkçe PDF kılavuzuna eklemek.

## Şu anki durum

- **Dördüncü koşu bitti ve depoda.** `aa53ba0` — "Run a fourth species as a positive
  control, and make the ablation a stage", 33 dosya, 2.333 ekleme, 31 silme.
  `origin/main` = `aa53ba0` (fetch ile doğrulandı). Çalışma ağacı temiz.
  Depoda toplam 19 commit, hepsi `EnisDaimon <161242319+EnisDaimon@users.noreply.github.com>`.
- **CI yeşil.** Koşu `51315915048`, `aa53ba0` üzerinde: lint, pipeline, test(3.10),
  test(3.12) — hepsi success.
- **Testler:** `pytest tests/` → 185 geçti, 1 uyarı, 97,22 s. `ruff check .` → temiz.
- **Kılavuz 42 → 50 sayfa.** Yalnızca yerelde:
  `~/Desktop/antibiotik_direnci_testi/amr-ml-kilavuz.pdf` (1.340.768 bayt).
  Depoya **bilerek eklenmedi** (kullanıcının açık isteği). `git ls-files` içinde 0 PDF.
- **TB planı sunuldu, onay bekliyor.** Hiçbir TB kodu yazılmadı, hiçbir config
  oluşturulmadı. Araştırma ölçümleri yapıldı (aşağıda).

### Dördüncü koşunun sonuçları (ölçülmüş)

Koleksiyon: oksasilin 50.536 satır → 24.381 genom → 23.967 etiketli
(12.658 R / 11.309 S, %52,8 R), **414 genom kendi etiketiyle çeliştiği için düştü**.
750 örneklendi, **715 QC'den geçti (%95,3)**, 242 özellik.

| Model | Rastgele AUROC | Gruplu AUROC | Optimism |
|---|---|---|---|
| Lojistik regresyon | 0,9963 | **0,9525** | 0,0438 |
| Gradyan artırma | 0,9972 | **0,9444** | 0,0528 |

`mecA` önem sırasında 15,80 ile bir sonraki özelliğin **3,1 katı**. Taşıyıcılık:
393 taşıyıcı (%55,0), PPV 0,9211, taşımayanlarda R oranı 0,0031 (322 genomda 1).
Dört genlik `known_genes` temel modeli gruplu **0,9508** — gradyan artırmayı geçiyor.

**Pozitif kontrol tuttu.** Beş önkayıtlı tahminden 2'si doğru çıktı. Bunlardan biri
(top-50'nin %10'u listede olacak) **yapı gereği imkânsızdı**: liste 4 girdilik, ikisi
mevcut, tavan %4.

### Bu koşunun asıl bulgusu

Optimism farkı **saflığı değil taşınabilirliği** ölçüyor. Büyük bir fark, rastgele
katman skorunun görülmemiş soylarda ayakta kalmayacağını söyler; soy sızıntısını
soya bağlı gerçek bir nedenden **ayırmaz**. `mecA` hem nedensel hem soya bağlı
(MRSA klonal yayılıyor), ve tam da bu yüzden fark 0,0438'de kaldı. BENCHMARK.md'nin
manşeti buna göre düzeltildi.

## İlgili dosyalar

Depo kökü: `/Users/daimon/Desktop/antibiotik_direnci_testi/amr-ml`

**Bu oturumda oluşturulanlar**

| Yol | Ne |
|---|---|
| `config.aureus.yaml` | Dördüncü tür profili, 289 satır; başlıkta beş önkayıtlı tahmin |
| `docs/aureus.md` | Koşunun anlatısı, 311 satır |
| `docs/aureus-report/` | `results/20261223T105352Z_oxacillin/` birebir kopyası + elle yazılmış `NOTE.md` |
| `docs/aureus-figures/` | `ablation_fluoroquinolone.{json,tsv}`, `cluster_summary.tsv`, `importance.tsv`, `lineage_only.oxacillin.json`, `lineage_only_summary.oxacillin.tsv`, `marker_carriage.oxacillin.json`, `mash_distances.summary.json` (dört türü birleştirilmiş), `qc_failures.tsv` |
| `tests/test_ablation.py` | 13 test |

**Bu oturumda değiştirilenler**

| Yol | Ne değişti |
|---|---|
| `scripts/coresistance_ablation.py` | Config sürücülü hale geldi: `AblationSpec` dataclass + `resolve_spec()`; CLI varsayılanları `None` |
| `Snakefile` | `ABLATION` / `ABLATION_LABEL` okunuyor; `rule all` ablasyon çıktısını koşullu istiyor |
| `workflow/rules/interpret.smk` | `rule ablation` eklendi |
| `config.pseudomonas.yaml` | Üçüncü koşunun ne ölçtüğünü kaydeden geriye dönük `interpret.ablation` bloğu |
| `BENCHMARK.md` | Dördüncü tür bölümü; Ölçülenler/Ölçülmeyenler satırları güncellendi |
| `README.md` | `docs/aureus.md` bağlantısı; Kısıtlar bölümüne optimism maddesi; test sayısı 164 → 185 (üç yerde) |
| `tests/test_documented_numbers.py` | `_population()` arama sırası `aureus-figures` ile başlıyor; 8 yeni test |

**Depo dışında kalanlar (bilerek)**

| Yol | Ne |
|---|---|
| `~/Desktop/antibiotik_direnci_testi/amr-ml-kilavuz.{pdf,md,css}` | Türkçe kılavuz, 50 sayfa |
| `/private/tmp/claude-501/s/918993194602/scratchpad/kilavuz/` | Kılavuzun kaynakları: `01.md`–`05.md`, `style.css`, `kilavuz.md`, `kilavuz.html`, `kilavuz.pdf` |
| `/private/tmp/claude-501/s/918993194602/scratchpad/tb/genomes/` | TB ölçümü için indirilen 24 genom (12 R / 12 S) |
| `/private/tmp/claude-501/s/918993194602/scratchpad/smvenv/` | Snakemake 8.30.0 buradaydı, **artık çalışmıyor** — bkz. "Ortam notları" |

**Depoda duran ama bu oturumun yazmadığı dosya**

| Yol | Ne |
|---|---|
| `etiket-kalitesi-tb.md` | **357 satır**, son yazım 2026-12-24 01:40. **Başka bir oturum yazdı** (scratchpad kimliği `374687827380`, bu notu yazan oturumunki `918993194602`). Üç bölüm: (a) TB planının 5. adımı — etiket kalitesi ölçümü; (b) **Ek 1** — planın 1. adımının, yani TB-Profiler fizibilitesinin kuru çözümlemesi; (c) **Ek 2** — planın 0. adımının, yani ortamı yeniden kurmanın kuru çözümlemesi. Takipsiz. |

> **Uyarı: bu notun yukarıdaki satırı bir kez eskidi.** Bu not 01:25'te yazıldığında
> dosya 215 satırdı ve yalnızca (a) bölümünü içeriyordu; Ek 1 ve Ek 2 01:29 ile 01:40
> arasında eklendi. İki oturum aynı çalışma kopyasında aynı izlenmeyen dosyalara
> yazıyor. **Tekrar deneme:** başka bir oturumun dosyasını tarif etmeden önce
> `wc -l` ve `ls -l` ile o anki halini ölç, satır sayısını not et, ve bu notun
> kendisinin de eskiyebileceğini varsay.

Kılavuzda bu oturumda değişenler: `02.md` (§3.13 "Dördüncü tür: cevabı bilinen bir
koşu", §3.14 "Pozitif kontrol tuttu", §3.15 "Dört koşu, ve manşetin düzeltilmesi"),
`04.md` (§6.1 maliyet tablosu beş sütuna çıktı), `05.md` (§8'e üç zayıflık, §9
sözlüğüne *Pozitif kontrol* ve *PBP2a / `mecA`*).

Kılavuzu yeniden üretme komutu (çalıştığı doğrulandı), `kilavuz/` içinde:

```
for f in 01 02 03 04 05; do sed 's|^\\newpage$|<div class="pagebreak"></div>|' $f.md; echo; done > kilavuz.md
pandoc kilavuz.md -o kilavuz.html --standalone --toc --toc-depth=2 --mathml \
  --css=style.css --metadata lang=tr --embed-resources
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless --disable-gpu --no-sandbox \
  --no-pdf-header-footer --virtual-time-budget=15000 \
  --print-to-pdf="$PWD/kilavuz.pdf" "file://$PWD/kilavuz.html"
```

## Neler değişti

1. **Ablasyon artık bir boru hattı aşaması.** Önce elle çalıştırılan bir betikti; şimdi
   `interpret.ablation` bloğundan sürülüyor ve `rule all` içinde. Blok yoksa aşama
   çıktı istemiyor, yani eski config'ler kırılmıyor.
2. **Dördüncü tür koştu ve pozitif kontrol tuttu.** Boru hattının **gen varlığı**
   biçimindeki mekanizmayı bulabildiği artık ölçülmüş durumda. Bu, önceki üç negatif
   sonucun yoruma açık olmaktan çıkmasını sağlıyor.
3. **Manşet düzeltildi.** "Optimism farkı sızıntıyı ölçer" iddiası, "farkın
   taşınabilirliği ölçtüğü, saflığı ölçmediği" ile değiştirildi — BENCHMARK.md,
   README.md kısıtları ve kılavuz §8'de.
4. **README'nin sayıları rapora bağlı kaldı.** 8 yeni test dördüncü koşunun her
   alıntılanan sayısını artefaktla karşılaştırıyor; test sayısı 185.
5. **Kümeleme eşiği değiştirilmedi.** 0,005'te bırakıldı; ham mesafe dağılımı önce
   raporlandı, karar kullanıcıya bırakıldı (süregelen kural).
6. **TB için hiçbir şey yazılmadı.** Sadece ölçüm ve plan.

## Başarısızlıklar ve nedenleri

### 1. Yanlış gen adları: `grlA` / `grlB`

Devralınan `qrdr: [gyrA, parC, parE]` grubunu, stafilokok literatürünün `grlA`/`grlB`
kullandığı gözlemine dayanarak `[gyrA, grlA, grlB]` olarak yazdım. **AMRFinderPlus
2026-10-29.1 bu tür için `parC_S80F`, `parE_D432N` üretiyor.** Sonuç
`build_matrices.log`'da görünür oldu: `qrdr>=1 duplicates gyrA>=1 exactly; dropped`.
İlk ablasyon 25 yerine **7** özellik kaldırdı. Düzeltme: `qrdr` geri alındı,
`burden_groups: [qrdr, gyrA, parC, parE]`, `snakemake --forcerun build_matrices`
(3 dakikanın altı; anotasyon ve Mash eskizleri önbellekteydi). Matris 238 → 242.
Geçersiz kalan `results/20261223T104525Z_oxacillin/` silindi.

> **Tekrar deneme.** Gen sembolleri literatürden değil **veritabanından** gelir.
> Bir grup adı yazmadan önce `AMRProt-mutation.tsv`'de o taxgroup için hangi
> sembollerin geçtiğine bak. Bu, *E. coli* organizma-adı hatasının aynı sınıfı —
> iki kez aynı yere düştük.

### 2. `rifampicin` sorgusu sıfır satır döndürdü

BV-BRC `rifampin` yazıyor. `rifampicin` → 0 satır, `rifampin` → 151.630 satır.

> **Tekrar deneme.** İlaç adını sorgulamadan önce sayıyı gör. Sıfır satır bir cevap
> değil, bir yazım hatası sinyali. Bu TB config'ine yorum olarak girmeli.

### 3. `conda activate amrml-bio` AMRFinderPlus veritabanını kaybettiriyor

`amrfinder -l` → "No valid AMRFinder database". Neden: veritabanı `CONDA_PREFIX`
üzerinden çözülüyor ve `/opt/anaconda3/share/amrfinderplus/data/2026-10-29.1`'de,
yani base prefix'te. Ortamı aktive etmek prefix'i kaydırıyor.

> **Tekrar deneme.** Ortamı aktive etme, PATH'i öne ekle:
> `PATH="/opt/anaconda3/envs/amrml-bio/bin:$PATH" <komut>`

### 4. `ruff check config.aureus.yaml` → 30 sözdizimi hatası

Python linter'ını bir YAML dosyasına doğrulttum. YAML'ın kendisi sorunsuzdu.

> **Tekrar deneme.** `ruff` yalnızca `.py`'ye. YAML'ı Python'la ayrıştırarak doğrula.

### 5. Testler yanlış anlamayı kodladı, config'i değil

`burden_groups`, `>=` işaretinden önceki belirteci eşliyor — bu normalde bir *gen*.
Yazdığım iki test bu yüzden `grlA` tuzağını yakalayamıyordu. Kendi
karşı-olgusal denememde tuzağı geri koydum ve **test yine geçti**: `gyrA` hem
önekler hem yanlış grup içinde olduğu için örtüşme kontrolü sağlanıyordu. Test
docstring'ini gerçek (daha zayıf) özelliği söyleyecek şekilde yeniden yazdım ve
asıl korumanın **artefakt tabanlı** olması gerektiğini belgeledim.

> **Tekrar deneme.** "Bu test şu hatayı yakalardı" demeden önce hatayı geri koy ve
> testin kırmızıya döndüğünü gör. Burada doğrulanmış koruma
> `test_the_ablation_removed_both_kinds_of_fluoroquinolone_feature` — 7 maddelik
> eski listeyle denendi, **başarısız oldu**, yani gerçekten koruyor.

### 6. Kılavuzun maliyet tablosunda uydurulmuş hassasiyet

*K. pneumoniae* ve *E. coli* için hiç ölçülmemiş medyan assembly boyutları
(5,5 Mb / 4,9 Mb) ve *S. aureus* anotasyonu için "~40 dk" yazmıştım. Düzeltme: ilk
ikisi yıldızla ve dipnotla işaretlendi; üçüncüsü loglardan ölçüldü — **3,1 CPU-saat,
genom başına 15,4 s**, ≈47 dakika duvar saati.

> **Tekrar deneme.** Bir tabloya sayı yazarken kaynağı yoksa hücreyi boş bırak veya
> "ölçülmedi" yaz. Makul görünen bir sayı, ölçülmüş bir sayı değildir.

### 7. `tests/test_ablation.py` toplanamadı

`AttributeError: 'NoneType' object has no attribute '__dict__'`. Neden: yoldan
yüklenen bir modülde `@dataclasses.dataclass`, sınıf gövdesi işlenirken tanımlayıcı
modülü `sys.modules` üzerinden çözüyor; yoldan yüklenen modül orada değil.
Düzeltme: `sys.modules["coresistance_ablation"] = ablation` satırı
`exec_module`'dan **önce**.

> **Tekrar deneme.** `spec.loader.exec_module()` çağırmadan önce modülü
> `sys.modules`'a kaydet.

### 8. README test sayısı üç kez yanlış çıktı

164 → 176 → 184 → 177 → 185. Sebep: sayı *toplanan* testleri sayıyor ve
parametrizasyon 8 atlama üretmişti. Parametrizasyon `ABLATION_PROFILES`'a daraltıldı
(import sırasında hesaplanıyor), sayı 185'te oturdu.

> **Tekrar deneme.** Sayıyı elle yazma; `pytest --collect-only -q | tail -1` çalıştır.

### 9. TB genomları için BV-BRC FTP erişilemedi

API yedeği çalıştı, 24/24 indi.

> **Tekrar deneme.** TB genomları için doğrudan API yolunu kullan, FTP'yi deneme.

### 10. AMRFinderPlus TB'yi hiç desteklemiyor

Bu bir hata değil, ölçülmüş bir engel — ama plana girdiği için burada:
`amrfinder -l` → 32 organizma, *Mycobacterium* eşleşmesi **0**.
`AMRProt-mutation.tsv` içinde *Mycobacterium* kaydı **0**.

> **Tekrar deneme.** TB'yi mevcut `02_annotate` ile koşmayı deneme; boş matris
> üretir. Yeni bir çağırıcı (TB-Profiler) gerekiyor.

### 11. Devralınan Mash ayarları TB'de çalışmıyor

24 genom, 276 çift üzerinden ölçüldü. Devralınan eşik 0,005'te çiftlerin **%83,7'si**
birleşiyor — koleksiyon tek kümeye çöker, gruplu CV diye bir şey kalmaz.
Ayrıca varsayılan sketch boyutu bu mesafelerde mesafeyi **%17 düşük** tahmin ediyor:

| Sketch | Medyan |
|---|---|
| 2.000 (devralınan) | 0,000706 |
| 20.000 | 0,000853 |
| 100.000 | 0,000837 |

> **Tekrar deneme.** TB'de `sketch_size: 2000` ile mesafe ölçme ve `cluster_threshold`
> 0,005'i devralma. Doğru aralık ~0,0005–0,0002, ama bu sayı **tam koleksiyon
> üzerinde yeniden ölçülmeden** sabitlenmemeli (süregelen kural: kümeleme garipse
> eşiği değiştirme, önce ölçümü göster).

### 12. `_POINT_MUTATION` nükleotit değişimlerini düşürüyor

Gerçek TB sembolleriyle test edildi:
`rpoB_S450L` → `('rpoB','S450L')` ✓, `katG_S315T` ✓, `gyrA_D94G` ✓, `embB_M306V` ✓,
`pncA_H57D` ✓, ama **`rrs_a1401g` → None**. Regex büyük harf + rakam bekliyor.
TB'de `rrs` a1401g (amikasin), `inhA` promotör c-15t, `eis` promotör c-14t gerçek
mekanizmalar; düzeltilmezse sessizce kaybolurlar.

> **Tekrar deneme.** TB çıktısını mevcut regex'e verip "çalıştı" sanma. Önce regex'i
> küçük harf nükleotit değişimlerini kabul edecek şekilde genişlet, sonra dört türün
> matrislerinin değişmediğini regresyon testiyle sabitle.

## Sıradaki adım

**TB planı sunuldu ve kullanıcının onayını bekliyor.** Onay gelmeden hiçbir aşamaya
başlanmamalı. Plan, onaylanırsa, şu sırayla:

0. **Snakemake'i kalıcı bir yere kur — ama sürümü sabitleyerek.** Plandan önce
   gelir, çünkü plandaki hiçbir aşama o olmadan koşturulamaz. Bkz. "Ortam notları".

   **Ölçüldü** (2026-12-24, `conda --dry-run`, kurulum yapılmadı; `etiket-kalitesi-tb.md`
   Ek 2): `amrml-bio`'da **Python yok** — 61 paket, hepsi biyoinformatik aracı ve Perl
   bağımlılıkları. Bu yüzden Snakemake kurmak hiçbir şeyi düşürmüyor, 88 yeni paket
   ekliyor; bağımlılık açısından bu adım güvenli. Ama sürüm sabitlenmezse motor değişir:

   | komut | seçilen |
   |---|---|
   | `conda install -n amrml-bio -c conda-forge -c bioconda snakemake` | **snakemake 9.27.2** + python 3.14.11 |
   | `conda install -n amrml-bio -c conda-forge -c bioconda 'snakemake=8.30.0'` | **snakemake 8.30.0** + python 3.12.16 |

   Dört koşunun hepsi 8.30.0 ile yapıldı; 9.x ana sürüm atlaması. 8.30.0 pini temiz
   çözülüyor: çakışma yok, düşürme yok.

   > **Kural.** `snakemake` değil, `snakemake=8.30.0` kur.

   **YAPILDI (2026-12-24).** `conda install -n amrml-bio -c conda-forge -c bioconda
   'snakemake=8.30.0' -y` koşuldu. Doğrulandı:

   | kontrol | sonuç |
   |---|---|
   | `snakemake --version` | **8.30.0** |
   | `amrml-bio` python | 3.12.16 (yeni) |
   | `ncbi-amrfinderplus` | **4.2.22** — değişmedi |
   | `mash` | **2.3 h62e72df_11** — değişmedi |
   | `amrfinder --version` | 4.2.22 |
   | `amrfinder -l` veritabanı | **2026-10-29.1** — hâlâ bulunuyor, 32 organizma, *Mycobacterium* 0 |

   Yani kurulum dört koşunun anotasyon zincirine dokunmadı.

   **Ama adım bitmedi.** `Snakefile:20` şunu diyor:

   ```python
   PY = sys.executable
   ```

   ve 14 kuralın hepsi `{params.py} <betik>.py` biçiminde çağrılıyor. Yani
   **Snakemake'i hangi python koşturursa boru hattının bütün bilim betiklerini de o
   koşturur.** `amrml-bio`'nun yeni python 3.12.16'sında şu an:

   | paket | durum |
   |---|---|
   | pandas | 2.3.3 (snakemake bağımlılığı olarak geldi) |
   | numpy | 2.5.5 |
   | pyyaml | 6.0.5 |
   | tabulate | 0.10.0 |
   | **scikit-learn** | **YOK** |
   | **scipy** | **YOK** |
   | **matplotlib** | **YOK** |
   | **amrml** (paketin kendisi) | **YOK** |

   Boru hattı bu haliyle ilk kuralda `ImportError` verir. Eksikler kurulmadan ve
   `pip install -e .` yapılmadan hiçbir aşama koşmaz.

   **BU DA YAPILDI (2026-12-24).**
   `conda install -n amrml-bio -c conda-forge -c bioconda scikit-learn scipy matplotlib -y`
   ardından `python -m pip install -e . --no-deps`. `ncbi-amrfinderplus 4.2.22`,
   `mash 2.3 h62e72df_11` ve veritabanı `2026-10-29.1` yine değişmedi.

   **Beklenmeyen sonuç: conda-forge'un bugünkü sürümleri dört koşununkilerle
   neredeyse birebir aynı çıktı.** "Güncel sürümler dört koşuyla aynı olmaz" varsayımı
   üç pakette yanlıştı; o varsayım anaconda **base**'in eski kanal anlık görüntüsünden
   geliyordu, conda-forge'dan değil.

   | paket | dört koşu (smvenv) | şimdi `amrml-bio`'da | durum |
   |---|---|---|---|
   | scikit-learn | 1.10.0 | **1.10.0** | birebir |
   | scipy | 1.18.1 | **1.18.1** | birebir |
   | matplotlib | 3.11.2 | **3.11.2** | birebir |
   | pandas | 3.1.2 | **3.1.2** (pip ile, aşağıya bak) | birebir |
   | numpy | ölçülmedi | 2.5.5 | karşılaştırılamaz |
   | tabulate / pyyaml | ölçülmedi | 0.10.0 / 6.0.5 | karşılaştırılamaz |
   | shap | ölçülmedi | **yok** | bkz. aşağıda |

   **pandas farkı pip ile kapatıldı (2026-12-24).**
   `python -m pip install 'pandas==3.1.2'` → 2.3.3 kaldırıldı, 3.1.2 kuruldu.
   `conda list` bunu `pandas 3.1.2 pypi_0 pypi` olarak gösteriyor, yani pip yönetimli.
   Artık dört paketin dördü de dört koşununkiyle birebir: **pandas 3.1.2,
   scikit-learn 1.10.0, scipy 1.18.1, matplotlib 3.11.2.**

   Doğrulandı: snakemake hâlâ 8.30.0, ve `work/test` silinip test profili sıfırdan
   yeniden koşuldu → **130/130 adım, çıkış 0, 1 dk 5 sn.** pandas 3 ana sürümü boru
   hattını kırmıyor.

   **pandas farkı conda ile kapatılamıyordu — ölçüldü.** `conda install 'pandas=3.1.2'`
   → `LibMambaUnsatisfiableError: nothing provides _python_rc needed by
   python-3.14.0rc3`. conda-forge'da pandas 3.1.2 yalnızca python 3.14 RC'ye karşı
   derlenmiş; snakemake 8.30.0'ın python 3.12.16'sıyla bir arada kurulamıyor.
   PyPI'de ise cp312 tekerleği **var** (`pip install --dry-run 'pandas==3.1.2'` →
   `pandas-3.1.2-cp312-cp312-macosx_11_0_arm64.whl`, bütün bağımlılıkları zaten
   karşılanmış). Yani fark kapatılabilir, ama conda paketinin üzerine pip ile.

   **`shap` bilerek kurulmadı.** `src/amrml/interpret.py:96` onu `try/except ImportError`
   içinde import ediyor ve yoksa permütasyon önemine düşüyor — yani kurmak veya
   kurmamak önem hesabını değiştirebilir. Dördüncü koşunun artefaktları kontrol edildi:
   `docs/aureus-figures/importance.tsv` (200 satır) ve `docs/aureus-report/top_features.tsv`
   (50 satır) içindeki `method` sütununun **tek değeri `coefficient`** —
   `shap` da `permutation` da yok. `metrics.json`'daki `"shap_max_samples": 500`
   yalnızca config yankısı, shap'in koştuğunun kanıtı değil. Yani alıntılanan
   `mecA` 15,80 sayısı lineer modelin katsayısından geliyor ve shap'ten etkilenmiyor.

   **Testler artık gerçek yığınla da koşuyor — ve sonuç birebir aynı.**
   `conda install -n amrml-bio -c conda-forge pytest -y` (pytest 9.2.0; kuru çözümleme
   önce yapıldı, yığına dokunmadığı doğrulandı, kurulumdan sonra pandas 3.1.2 /
   sklearn 1.10.0 / scipy 1.18.1 / matplotlib 3.11.2 teyit edildi).

   | koşu | yorumlayıcı | yığın | sonuç | süre |
   |---|---|---|---|---|
   | belgelenmiş komut | `/opt/anaconda3/bin/pytest` (py 3.13, pytest 8.4.2) | pandas 2.3.3 / sklearn 1.7.2 | **185 passed, 1 warning** | 100,98 sn |
   | boru hattının yığını | `/opt/anaconda3/envs/amrml-bio/bin/pytest` (py 3.12.16, pytest 9.2.0) | pandas 3.1.2 / sklearn 1.10.0 | **185 passed, 1 warning** | 72,82 sn |

   Tek uyarı iki koşuda da aynı test ve aynı mesaj
   (`test_single_class_truth_gives_undefined_auroc` → sklearn'ün
   "y_pred contains classes not in y_true"); yalnızca dosya yolu ve satır numarası
   sklearn sürümüne göre farklı. Hiçbir koşuda failed/skipped/error yok.

   Bunun **iki** okuması var, ikisi de doğru:

   - **İyi haber.** pandas 2 → 3 ve sklearn 1.7 → 1.10 farkı kütüphane kodunda
     görünür bir kırılma yaratmıyor; "pandas 3'e özgü bir hata testlerden geçip koşuda
     patlar" endişesi bu yığınlar arasında ölçüldü ve gerçekleşmedi.
   - **Kötü haber.** Testler iki yığını **hiç ayırt etmiyor**. Yani test paketi sürüm
     kaymasına karşı bir koruma **değil**; 185 testin geçmesi yığının doğru olduğunu
     göstermez, yalnızca artefakt sayılarının yerinde olduğunu gösterir.

   > **Dikkat: karşılaştırmada iki değişken birden oynadı** — yığın *ve* pytest ana
   > sürümü (8.4.2 → 9.2.0). Sonuçlar aynı çıktığı için bu bir sorun yaratmadı, ama
   > farklı çıksaydı hangisinden kaynaklandığı ayrılamazdı. Gelecekte böyle bir
   > karşılaştırma yapılacaksa pytest sürümü de sabitlenmeli.

   **Doğrulandı: boru hattı koşuyor.**
   `snakemake --profile workflow/profiles/test` → **130/130 adım, çıkış 0, 1 dk 23 sn**,
   `/opt/anaconda3/envs/amrml-bio/bin/python3.12` ile (yani `PY = sys.executable`
   gerçekten böyle davranıyor). Çalışma ağacı temiz kaldı: yalnızca iki izlenmeyen
   `.md` dosyası. `--profile test` **yanlış çağrı** — doğrusu
   `--profile workflow/profiles/test` (README satır 62); yanlışı
   "profile given but no config.yaml found" hatası veriyor.

   **Ve `environment.yml` bu sorunu çözmüyor — ölçüldü, hiçbir şey sabitlenmemiş:**
   `snakemake-minimal>=8.0`, `pandas>=2.0`, `scikit-learn>=1.5`, `scipy>=1.10`,
   `matplotlib>=3.7` — hepsi yalnızca alt sınır. Dosyadan bugün bir ortam kurulsa
   dört koşunun yığını değil, günün güncel sürümleri gelir. Ayrıca dosya ortamı
   `amr-ml` diye adlandırıyor (`amrml-bio` değil) ve `panaroo` ile `unitig-counter`
   içeriyor — ikisi de bu makinede osx-arm64'te çözülmemişti, yani bu dosya bu makinede
   hiç başarıyla uygulanmamış.

   > **Açık karar.** Kurulan `snakemake` (tam paket), `environment.yml`'nin dediği
   > `snakemake-minimal` değil. İkisi şu an birbirini tutmuyor; ya dosya güncellenmeli
   > ya kurulum değiştirilmeli.

   Bu adım tek satırlık bir iş **değil**: dört koşunun bilimsel yığını bu makinede
   artık hiçbir yerde yok, yalnızca bu notta yazılı sürüm numaraları olarak var.
   Bkz. "Ortam notları → Dört koşunun yığını kayıp".

1. **Fizibilite — bağımlılık kapısı AÇILDI, ama iki düzeltme var.**
   Ölçüldü (2026-12-24, `conda --dry-run`, kurulum yapılmadı; `etiket-kalitesi-tb.md`
   Ek 1). Ortam listesi sonradan doğrulandı: yeni ortam oluşmadı.

   **(a) Hizalayıcı bağımlılıkları osx-arm64'te çözülüyor.**
   `conda create --dry-run -n _tbp_probe -c conda-forge -c bioconda tb-profiler`
   → 169 paket, çözüm başarılı. Hepsi yerel osx-arm64 derlemesi: tb-profiler 7.0.1
   (noarch), minimap2 2.31, bwa 0.7.19, samtools 1.21, bcftools 1.21, htslib 1.21,
   freebayes 1.3.10, delly 1.3.3, bedtools 2.31.1, pysam 0.23.3, gatk4 4.6.2.0
   (noarch). Panaroo ve `unitig-counter`'ı öldüren sorun tekrarlamıyor.

   **(b) `amrml-bio`'ya KURMA — dört koşuyu bozar.**
   `conda install --dry-run -n amrml-bio ... tb-profiler` çözülüyor, fakat düşürdükleri:

   ```
   ncbi-amrfinderplus   4.2.22-h191c27e_0  -->  4.2.7-h3496714_0
   mash                 2.3-h62e72df_11    -->  2.3-ha432629_9
   capnproto, curl, gsl, icu, libcurl, libsqlite, zstd
   ```

   `amrml-bio`'daki mevcut sürümler doğrulandı: `ncbi-amrfinderplus 4.2.22`,
   `mash 2.3 h62e72df_11`, veritabanı `/opt/anaconda3/share/amrfinderplus/data/2026-10-29.1`.
   Dört koşunun bütün artefaktları bu ikisiyle üretildi. 4.2.7'ye düşmek hangi genlerin
   ve mutasyonların çağrıldığını değiştirir ve 2026-10-29.1 veritabanını kabul
   etmeyebilir; `mash` ise kümeleme aracı. 0. ve 1. adımın ikisi de `amrml-bio`'yu
   hedeflerse hasar birikir.

   > **Düzeltme.** TB-Profiler ayrı bir ortama (`amrml-tb`) kurulmalı; orada temiz
   > çözülüyor ve mevcut hiçbir şeye dokunmuyor. Snakemake `amrml-bio`'ya girebilir,
   > ama `=8.30.0` pini ile.

   **(c) Planda olmayan yeni engel: girdi biçimi.**
   Boru hattının elinde montajlanmış FASTA var (`.fna`). TB-Profiler'ın **belgelenmiş**
   girdileri FASTQ (`-1` / `-2`) ve hazır BAM (`-a`). Resmî belgelerde (gitbook +
   GitHub README + CHANGES.md, 2026-12-24'te okundu) `--fasta` ya da kontig hizalama
   modu **geçmiyor**; belgeler zaten güncel değil (Docker imajı 4.3.0'a sabitlenmiş,
   7.x yalnızca CHANGES.md'de). Bu çözülmezse TB kolu ya SRA'dan ham okuma indirmeyi
   gerektirir (izolat başına ~4 MB montaj yerine ~1 GB FASTQ; 750 izolat için yüzlerce
   GB) ya da başka bir çağırıcı — yani plan 2. adımda değil, **burada** durur.
   Bağımlılık sorusundan daha sert bir engel olabilir.

   Mutasyon adlandırma: belgelerde yalnızca *kütüphane* (tbdb.csv) formatı var, HGVS
   olarak — `p.Ser450Leu`, `r.1401a>g`, `c.-7A>G`. JSON **çıktısının** anahtar adları
   ve değer biçimi hiçbir sayfada yok. Yani 12. başarısızlığın düzeltme hedefi de
   henüz bilinmiyor: `rrs_a1401g` mı gelecek, `r.1401a>g` mi, ölçülmeden belli değil.

   **Kalan iş bu adımda:** ayrı ortamı kur, `tb-profiler profile --help` ile `--fasta`
   var mı bak, `tb-profiler update_tbdb` çalıştır (boyutu belgelenmemiş), 24 genomluk
   örnekte koş, gerçek bir `results/<prefix>.results.json` incele.
2. **Çağırıcı entegrasyonu.** `src/amrml/annotate.py`'ye `run_tbprofiler` +
   `parse_tbprofiler`; çıktıyı `HIT_COLUMNS` sözleşmesine
   (`genome_id, gene_symbol, gene_class, gene_subclass, identity, coverage, tool`)
   ve mutasyonları `gen_DEĞİŞİM` biçimine normalize et.
   `annotate.amr.tool: amrfinder | tbprofiler` config anahtarı. Birim testler sahte
   TB-Profiler JSON'u üzerinden — ağ yok.
3. **Nükleotit mutasyonları.** `_POINT_MUTATION`'ı genişlet (bkz. başarısızlık 12).
4. **Soy kümelemesi.** TB-Profiler izolat başına soy çağrısını (L1–L7) zaten üretiyor.
   Bunu `clusters.tsv` için alternatif kaynak yap ve Mash eşiğiyle yan yana ölç.
   Biyolojik soy etiketi, ayarlanmış bir Mash eşiğinden hem daha sağlam hem de
   "parametreyi sonuca uydurma" kuralına daha uygun.
5. **Etiket kalitesi — ÖLÇÜLDÜ, karar alındı.**

   *Aşağıdaki paragraf planın özgün halidir ve artık geçersizdir; kayıt olsun diye
   duruyor:* "Rifampin'de 33.179 etiketli genom var ama **11.263'ü (%25)** kendi
   etiketiyle çelişiyor — önceki en kötü oran 414 idi (%1,7). Çelişkinin neye göre
   dağıldığını ölç (ilaç, yıl, yöntem) ve sonuca göre rifampin'de kal ya da daha temiz
   bir ilaca geç. Rifampin yine de en iyi aday: `rpoB` RRDR bölgesi direncin ~%95'ini
   açıklıyor." 

   **Başka bir oturum bu adımı ölçmüş ve karar alınmış:** `etiket-kalitesi-tb.md`
   (bkz. yukarıdaki "Depoda duran ama bu oturumun yazmadığı dosya"). Bu adıma
   başlamadan önce o dosya okunmalı.

   O ölçümün sonucu, yukarıdaki "%25'e karşı %1,7" gerekçesini **çürütüyor**: bir genom
   ancak en az iki etiketli satırı varsa kendisiyle çelişebilir, ve oksasilin
   genomlarının %93,1'i tek satırlı. Çelişebilen genomlar üzerinden iki oran da aynı:
   rifampin %27,39 (11.263/41.116), oksasilin %24,61 (414/1.682). TB'nin etiketleri
   zaten koştuğumuz türe göre kirli değil.

   **Kullanıcı kararı (2026-12-24): rifampin'de kalındı, ama çelişkili 11.263 genom
   atılmayacak — ayrı bir katman olarak ölçülecek.** Temiz 33.179 üzerinde eğit, sonra
   modelin çelişkili genomlara ne dediğini raporla. Ara olasılıklar → çelişkiler
   gerçekten sınırda izolatlar (düşük düzeyli `rpoB` I491F / L430P); kendinden emin
   ayırma → küratörlük gürültüsü, bir kısmı geri kazanılabilir.

   Doğrulama durumu: taban sayıları (151.630 satır, 33.179 kalan, 11.263 çelişkili) bu
   notunkilerle tutuyor. Ham TSV'ler ve `fetch.py` ölçümü yapan oturumun scratchpad'inde
   (`/private/tmp/claude-501/s/374687827380/scratchpad/tblabels/`) duruyor, yani
   yeniden ölçmek dakikalar sürer — ama scratchpad kalıcı değil.
6. **Koşu.** Tahminleri önceden `config.tuberculosis.yaml`'a yaz, koş, raporla.

**Bu koşunun bilimsel değeri:** dördüncü koşu boru hattının **gen varlığı**
biçimindeki mekanizmayı bulabildiğini gösterdi. TB, **nokta mutasyonu** biçimindeki
mekanizma için aynı soruyu sorar — kılavuz §8'de bu oturumda yazılan boşluk tam
olarak buydu.

### Süregelen kurallar (bir sonraki oturum için)

- **Kümeleme garipse eşiği değiştirme — önce ham ölçümü göster, kararı kullanıcıya
  bırak.** Dördüncü koşuda uygulandı (0,005 dokunulmadan bırakıldı).
- **Kılavuz PDF'i depoya girmez.** Yalnızca kullanıcının masaüstünde durur.
- **Commit kimliği `EnisDaimon <161242319+EnisDaimon@users.noreply.github.com>`.** Kullanıcının kişisel hesap
  kullanıcı adı commit'lerde, commit mesajlarında ve depoya giren hiçbir dosyada geçmez
  — depo public.
- **Bir koşu = bir commit.** Kullanıcı daha ince commit'leri açıkça reddetti.
- **`known_genes` temel modelini alıntılamadan önce taşıyıcılık oranlarını ölç.**
- **`~/Desktop/basket` commit'leri bir daha gündeme getirilmez.**

### Ortam notları

#### Snakemake artık çalışmıyor — koşudan önce kurulması gerekiyor

Dördüncü koşu boyunca Snakemake 8.30.0 bir venv'de duruyordu, hiçbir conda
ortamında değil:
`/private/tmp/claude-501/s/918993194602/scratchpad/smvenv/bin/snakemake`.
Bu oturumun sonunda, 2026-12-24'te, **o venv bozulmuş halde bulundu.**

```
$ .../smvenv/bin/snakemake --version
ModuleNotFoundError: No module named 'snakemake.cli'
```

`site-packages` kısmen silinmiş: `snakemake` 14 girdi, `pytest/` içinde yalnızca
`__pycache__`, `_pytest` 60+ yerine 7 girdi. Başlatıcı betikler yerinde duruyor,
paketlerin içi boşalmış — yani dizin listesi aldatıcı, `--version` çağırmadan
çalıştığı sanılabilir.

> **Tekrar deneme.** Bu yoldaki `snakemake`'i çağırıp çalıştığını varsayma.
> Bir sonraki koşudan önce Snakemake'i **kalıcı bir yere** kur (conda ortamı,
> tercihen `amrml-bio`) ve `snakemake --version` ile doğrula. Scratchpad bir kurulum
> yeri değil; bu bozulma tam olarak bunun kanıtı.

Testler hâlâ koşuyor, ama venv'le değil: `/opt/anaconda3/bin/pytest`
(`pytest tests/ --collect-only -q` → 185 test).

#### Diğer

- `smvenv` içinde pandas 3.1.2, sklearn 1.10.0, scipy 1.18.1, matplotlib 3.11.2
  kuruluydu (bu sürümler bozulmadan önce ölçüldü; paketlerin şu anki durumu
  doğrulanmadı). **Biopython yok — boru hattı da hiç import etmiyor**
  (grep ile doğrulandı).
- `amrml-bio`'da **Python yok**: 61 paket, hepsi biyoinformatik aracı ve Perl
  bağımlılıkları (blast 2.17.0, hmmer 3.4, mash 2.3, ncbi-amrfinderplus 4.2.22).

#### Dört koşunun yığını kayıp

Bozulan `smvenv`'in sürümleri artık yalnızca yukarıdaki satırda, bir not olarak duruyor.
Bugün makinede bulunan tek alternatif `/opt/anaconda3` (base), ve **her paketi daha
eski** (2026-12-24'te ölçüldü):

| paket | smvenv (dört koşu) | anaconda base (bugün) |
|---|---|---|
| pandas | 3.1.2 | **2.3.3** |
| scikit-learn | 1.10.0 | **1.7.2** |
| scipy | 1.18.1 | **1.16.3** |
| matplotlib | 3.11.2 | **3.10.6** |
| numpy | ölçülmedi | 2.3.5 |

pandas 3 → 2 bir ana sürüm düşüşü, scikit-learn 1.10 → 1.7 üç minör sürüm. sklearn
minör sürümleri varsayılan çözücüleri ve parametreleri değiştirir; yani base ile
koşulan bir boru hattı dört koşuyu **yeniden üretmez**.

185 test base'in `pytest`'iyle geçiyor, ama bu yığının eşdeğer olduğunu göstermez:
o testler artefakt sayılarını okuyor, modeli yeniden eğitmiyorlar.

> **Kontrol edildi (2026-12-24): `environment.yml` hiçbir şeyi sabitlemiyor.**
> Hepsi alt sınır (`pandas>=2.0`, `scikit-learn>=1.5`, `snakemake-minimal>=8.0`, …),
> yani dosyadan kurulan ortam dört koşunun yığını olmaz. Bir sonraki koşu
> öncekilerle karşılaştırılacaksa sürümler önce bu dosyaya yazılmalı — ve bu
> uyumsuzluk artefakt sayıları değişmeden de ortaya çıkabilir, çünkü
> karşılaştırmayı yapan 185 test modeli yeniden eğitmiyor.
- AMRFinderPlus için: ortamı aktive etme, PATH'i öne ekle (bkz. başarısızlık 3).
