# TB etiket kalitesi ölçümü

Tarih: 2026-12-24. Kod yazılmadı, TB-Profiler kurulmadı, depoya hiçbir şey commit
edilmedi. Yalnızca BV-BRC `genome_amr` ve `genome` çekirdeklerine sorgu.

Veri: `/private/tmp/claude-501/s/374687827380/scratchpad/tblabels/` (geçici).
Betikler: `fetch.py`, `analyse.py`, `summary.py`, `bias.py`, `decision.py`, `meta.py`.

## Sorulan soru

Devir notu, rifampin'de 33.179 etiketli genom olduğunu ama 11.263'ünün (%25) kendi
etiketiyle çeliştiğini, önceki en kötü oranın ise %1,7 (414 genom, *S. aureus*
oksasilin) olduğunu kaydetmişti. Soru: bu çelişki neye göre dağılıyor, ve kalan
"temiz" kısım yanlı mı?

## Doğrulanan taban sayılar

Devir notundaki sayılar birebir yeniden üretildi:

| | ölçülen |
|---|---|
| `eq(taxon_id,1773),eq(antibiotic,rifampin)` ham satır | 151.630 |
| ikili etiketi olan satır | 97.000 |
| etiketli genom | 44.442 |
| çelişkili genom | 11.263 (%25,34) |
| kalan | 33.179 |

`rifampicin` yine 0 satır döndürüyor, `rifampin` 151.630 — devir notundaki yazım
uyarısı geçerli.

## Bulgu 1: %25 ile %1,7 karşılaştırması geçersiz

Bir genom ancak **en az iki etiketli satırı varsa** kendisiyle çelişebilir. İki
koleksiyonun ölçüm derinliği taban tabana zıt:

| | tek satırlı genom | çok satırlı genom |
|---|---|---|
| *S. aureus* oksasilin | 22.699 (%93,1) | 1.682 |
| *M. tuberculosis* rifampin | 3.326 (%7,5) | 41.116 |

Oksasilin genomlarının %93'ü **yapı gereği** çelişemez. Çelişebilenler üzerinden
hesaplandığında iki oran neredeyse aynı:

| | çelişebilen genom | çelişkili | oran |
|---|---|---|---|
| *S. aureus* oksasilin | 1.682 | 414 | **%24,61** |
| *M. tuberculosis* rifampin | 41.116 | 11.263 | **%27,39** |

Yani TB'nin etiketleri, zaten koştuğumuz türe göre kayda değer biçimde daha kirli
**değil**. Planın 5. adımındaki "%25'e karşı %1,7" gerekçesi bir ölçüm derinliği
yanılsamasıydı. Bu ölçümü ilk sıraya almak için öne sürdüğüm gerekçe de böylece
çürüdü.

## Bulgu 2: ama TB'de oksasilinde hiç olmayan bir sorun var

Çelişkili genomların satırlarında `laboratory_typing_method`, `testing_standard`,
`measurement`, `measurement_sign`, `measurement_value` alanlarının **hepsi birden
boş** olanlar:

| | çelişkili genom | hiç provenansı olmayan | pay |
|---|---|---|---|
| *S. aureus* oksasilin | 414 | **0** | %0,0 |
| *M. tuberculosis* rifampin | 11.263 | **7.471** | %66,3 |

Örnek (`1733.100`, `1733.10005`, `1733.10007` — her birinin iki satırı):

```
genome_id   resistant_phenotype  method  standard  measurement  sign  value
1733.100    Resistant            <NA>    <NA>      <NA>         <NA>  <NA>
1733.100    Susceptible          <NA>    <NA>      <NA>         <NA>  <NA>
```

Oksasilinde her çelişki, en az bir metadata alanında ayrışan iki satır arasındaydı —
yani ilkesel olarak hakem bulunabilirdi. TB'de çelişkilerin üçte ikisinde hakem
olacak hiçbir alan yok: iki çıplak iddia, biri R biri S. Bunlar "iki gerçek test
anlaşamadı" değil, "iki kayıtsız beyan" görünümünde.

Çelişkili 11.263 genomun yapısı:

| etiketli satır | R diyen | genom | durum |
|---|---|---|---|
| 2 | 1 | 7.602 | **tam berabere — bu veriden etiketlenemez** |
| 3 | 1 | 3.092 | çoğunluk S |
| 3 | 2 | 569 | çoğunluk R |

## Bulgu 3: düşen küme rastgele değil

Çoğunlukla çözülebilen 3.661 çelişkili genomun R oranı ile kalan temiz kümeninki
aynı değil, ve iki türde **ters yönde** sapıyor:

| | temiz küme R oranı | çözülebilen çelişkililerin R oranı |
|---|---|---|
| *M. tuberculosis* rifampin | 0,3626 (33.179 genom) | **0,1554** (3.661 genom) |
| *S. aureus* oksasilin | 0,5281 (23.967 genom) | **0,8447** (161 genom) |

Çelişkileri atmak rifampin'de kalan kümeyi dirence doğru **zenginleştiriyor**,
oksasilinde ise dirençten **fakirleştiriyor**. Oksasilinde bu 161 genomluk bir
etkiydi; TB'de 3.661 genom, artı hiç etiketlenemeyen 7.602 genom.

Coğrafi dağılım da düzgün değil. Çelişebilen genomlar içinde çelişki oranı
(≥200 genomlu ülkeler):

| ülke | genom | çelişki |
|---|---|---|
| Çin | 857 | %41,4 |
| Güney Afrika | 1.656 | %33,9 |
| Birleşik Krallık | 4.048 | %31,2 |
| Kanada | 2.715 | %29,5 |
| Rusya | 1.786 | %27,8 |
| Hindistan | 2.219 | %26,9 |
| İtalya | 770 | %12,6 |
| Özbekistan | 294 | %11,2 |

%11 ile %41 arası, 3,7 katlık bir yayılım. Çelişkileri atmak koleksiyonun coğrafi —
dolayısıyla soy — bileşimini değiştiriyor, ki gruplu CV'nin ölçtüğü tam olarak budur.

Montaj kalitesi bir açıklama **değil**: çelişkili ve temiz grupların medyan
`checkm_completeness` değeri aynı (99,86), kontaminasyon 0,29'a karşı 0,36, kontig
sayısı 182'ye karşı 147.

`collection_year` 44.608 genomun 36.425'inde boş, yani yıla göre bir analiz
koleksiyonun %82'sini dışarıda bırakıyor. Veri olan yıllarda oran %8,9 (2009) ile
%44,8 (2011) arasında — ama bu alt küme temsilci değil.

## Çürütülen hipotez

Etiketli genomların 33.147'si `1773.*`, 11.295'i `1733.*` önekli. Çelişkili genom
sayısı (11.263) ikinci bloğun boyutuna neredeyse eşit olduğu için, "çelişki aslında
aynı izolatların iki taksonomi altında çift kaydı" hipotezini kurdum. **Yanlış
çıktı:**

- çelişki oranı `1733` bloğunda %30,2, `1773` bloğunda %23,7 — ayrışma yok;
- suş adları örtüşmüyor: 30.680 ad `1773`'te, 11.100 ad `1733`'te, ortak yalnızca 26.

İki blok farklı izolatlar. Sayıların yakınlığı rastlantı. Temiz bir açıklama olurdu,
olmadı.

## Bulgu 4: ilaç seçimi her şeyden baskın

Aynı analiz TB'nin yedi ilacına ve oksasilin kontrolüne uygulandı:

| ilaç | etiketli | çelişebilen | çelişkili | çelişebilen içinde | provenanssız | kalan | kalanın R oranı |
|---|---|---|---|---|---|---|---|
| amikasin | 44.441 | 37.819 | 958 | **%2,5** | 699 | 43.483 | 0,055 |
| moksifloksasin | 44.300 | 4.670 | 527 | %11,3 | 12 | 43.773 | 0,110 |
| pirazinamid | 44.300 | 10.606 | 1.325 | %12,5 | 236 | 42.975 | 0,277 |
| **izoniazid** | 44.443 | 41.150 | 5.728 | **%13,9** | 4.300 | **38.715** | **0,384** |
| *(oksasilin kontrolü)* | 24.381 | 1.682 | 414 | %24,6 | 0 | 23.967 | 0,528 |
| **rifampin** | 44.442 | 41.116 | 11.263 | **%27,4** | 7.471 | 33.179 | 0,363 |
| etambutol | 44.441 | 40.821 | 17.134 | %42,0 | 13.215 | 27.307 | 0,214 |
| streptomisin | 44.443 | 38.760 | 21.632 | **%55,8** | 19.087 | 22.811 | 0,502 |

Streptomisin ve etambutol kullanılamaz. Amikasin ve moksifloksasin temiz ama
amikasin %5,5 R ile aşırı dengesiz, moksifloksasinin ise genomlarının yalnızca
%10,5'inde ikinci bir satır var — yani çelişkisizliği büyük ölçüde ölçülmemişlikten
geliyor.

**İzoniazid her eksende rifampin'i geçiyor:** çelişki oranının yarısı, 5.536 daha
fazla kullanılabilir genom, daha iyi sınıf dengesi.

## Karar için ödünleşim

Sayılar izoniazidi işaret ediyor, ama bir pozitif kontrolün amacı açısından
rifampin'in bir üstünlüğü var ve bunu saklamak doğru olmaz:

- **rifampin**: mekanizma tek bir bölgede toplanmış (`rpoB` RRDR, direncin ~%95'i),
  hepsi büyük harf aminoasit değişimi, yani mevcut `_POINT_MUTATION` regex'i
  değişmeden çalışır. Pozitif kontrol olarak en keskin test: boru hattı `rpoB_S450L`'yi
  bulamıyorsa hiçbir nokta mutasyonunu bulamaz. Bedeli: %27,4 çelişki, coğrafi olarak
  düzgün dağılmamış 11.263 genom kaybı.
- **izoniazid**: etiketler iki kat temiz, ama mekanizma dağınık (`katG` S315T +
  `inhA` promotör **c-15t**). Promotör varyantı küçük harf nükleotit değişimi, yani
  devir notundaki 12. başarısızlığın düzeltilmesi **önkoşul** hale gelir; aksi halde
  mekanizmanın bir kısmı sessizce kaybolur ve negatif sonucu yorumlayamayız.

Yani: rifampin temiz mekanizma + kirli etiket, izoniazid temiz etiket + kirli
mekanizma.

### Önerilen üçüncü yol

Rifampin'de kal, **ama çelişkili 11.263 genomu atma — ayrı bir katman olarak sakla.**
33.179 temiz genom üzerinde eğit, sonra modelin çelişkili genomlara ne dediğini
raporla:

- model onlara ara olasılıklar veriyorsa, çelişkiler gerçekten sınırda izolatlardır
  (düşük düzeyli direnç, `rpoB` I491F / L430P gibi kritik konsantrasyonun altında
  kalan varyantlar) — yani veri kirli değil, fenotip gerçekten belirsiz;
- model onları kendinden emin biçimde ikiye ayırıyorsa, çelişki küratörlük gürültüsüdür
  ve 11.263 genomun bir kısmı geri kazanılabilir.

Bu, etiket sorununu bir engel olmaktan çıkarıp bir **ölçüme** dönüştürür, ek maliyeti
yoktur (genomlar zaten koleksiyonda), ve projenin süregelen kuralına uyar: garipliği
görünce parametreyi değiştirme, önce ölçümü göster.

## Ölçülmeyenler

- Çelişkinin **submitting institution / BioProject** kırılımı. `genome_amr` bu alanı
  taşımıyor; `genome` çekirdeğinde `bioproject_accession` var ama sorgulanmadı.
- İzoniazid, etambutol ve streptomisin için coğrafi kırılım (yalnızca rifampin için
  yapıldı).
- Çelişkili genomların gerçekten sınırda olup olmadığı. Bu genotip gerektirir, yani
  TB-Profiler'sız ölçülemez — yukarıdaki üçüncü yolun bütün amacı bu.
- `collection_year` kırılımının güvenilir hali (veri %82 eksik).

## Ortam notu: devir notu artık bu noktada yanlış

`/private/tmp/claude-501/s/918993194602/scratchpad/smvenv` **bozuldu.** Paketlerin
dosyaları 24 Aralık 00:00'da silinmiş (dizinler duruyor, içleri boş):
`snakemake --version` → `ModuleNotFoundError: No module named 'snakemake.cli'`,
`import pandas` → boş namespace paketi.

Hâlâ duranlar: `tb/genomes/` (24 `.fna`, 120 MB) ve `kilavuz/` (tüm kaynaklar + PDF).

Bu ölçüm `/opt/anaconda3/bin/python` (pandas 2.3.3) ile yapıldı. **Bir sonraki koşudan
önce Snakemake yeniden kurulmalı** ve bu sefer kalıcı bir yere.

---

# Ek: TB-Profiler fizibilitesi (kuru çözümleme, kurulum yapılmadı)

Karar verildikten sonra planın 1. adımı, **hiçbir şey kurmadan**, `conda --dry-run`
ile yoklandı. Ortam listesi sonradan doğrulandı: yeni ortam oluşmadı, yalnızca
`base` ve `amrml-bio` duruyor.

## Kapı açıldı: bağımlılıklar osx-arm64'te çözülüyor

`conda create --dry-run -n _tbp_probe -c conda-forge -c bioconda tb-profiler`
→ **169 paket, çözüm başarılı.** Hizalayıcıların hepsi yerel osx-arm64 derlemesi:

| paket | sürüm | kanal/platform |
|---|---|---|
| tb-profiler | 7.0.1 | bioconda/noarch |
| minimap2 | 2.31 | bioconda/osx-arm64 |
| bwa | 0.7.19 | bioconda/osx-arm64 |
| samtools | 1.21 | bioconda/osx-arm64 |
| bcftools | 1.21 | bioconda/osx-arm64 |
| htslib | 1.21 | bioconda/osx-arm64 |
| freebayes | 1.3.10 | bioconda/osx-arm64 |
| delly | 1.3.3 | bioconda/osx-arm64 |
| bedtools | 2.31.1 | bioconda/osx-arm64 |
| pysam | 0.23.3 | bioconda/osx-arm64 |
| gatk4 | 4.6.2.0 | bioconda/noarch |

Panaroo ve `unitig-counter`'ı öldüren osx-arm64 sorunu burada tekrarlamıyor.

## Ama planın "amrml-bio'ya kur" adımı dört koşuyu bozardı

`conda install --dry-run -n amrml-bio ... tb-profiler` çözülüyor, **fakat düşürdükleri:**

```
ncbi-amrfinderplus   4.2.22-h191c27e_0  -->  4.2.7-h3496714_0
mash                 2.3-h62e72df_11    -->  2.3-ha432629_9
capnproto, curl, gsl, icu, libcurl, libsqlite, zstd  (hepsi düşürülüyor)
```

`amrml-bio`'daki mevcut sürümler doğrulandı: `ncbi-amrfinderplus 4.2.22`,
`mash 2.3 h62e72df_11`, veritabanı `/opt/anaconda3/share/amrfinderplus/data/2026-10-29.1`.
Dört koşunun bütün artefaktları bu ikisiyle üretildi. AMRFinderPlus'ı 4.2.7'ye
düşürmek, hangi genlerin ve mutasyonların çağrıldığını değiştirir ve 2026-10-29.1
veritabanını kabul etmeyebilir; `mash` ise kümeleme aracı.

> **Düzeltme.** TB-Profiler `amrml-bio`'ya **kurulmamalı**. Ayrı bir ortam
> (`amrml-tb`) temiz çözülüyor ve mevcut hiçbir şeye dokunmuyor. Planın 1. adımı
> bu noktada yanlıştı.

## Planda olmayan yeni engel: girdi biçimi

Boru hattının elinde **montajlanmış FASTA** var (`.fna`). TB-Profiler'ın belgelenmiş
girdileri ise FASTQ (`-1` / `-2`) ve hazır BAM (`-a`). Resmî belgelerde (gitbook +
GitHub README + CHANGES.md, 2026-12-24'te okundu) `--fasta` ya da kontig hizalama
modu **geçmiyor**; belgeler zaten güncel değil (Docker imajı 4.3.0'a sabitlenmiş,
7.x yalnızca CHANGES.md'de).

Bu çözülmezse TB kolu ya SRA'dan ham okuma indirmeyi gerektirir (izolat başına
~4 MB montaj yerine ~1 GB FASTQ; 750 izolat için yüzlerce GB) ya da başka bir
çağırıcı. Bağımlılık sorusundan **daha sert** bir engel olabilir.

Mutasyon adlandırma da belgelerde yalnızca *kütüphane* (tbdb.csv) formatı için
verilmiş, HGVS: `p.Ser450Leu`, `r.1401a>g`, `c.-7A>G`. JSON **çıktısının** anahtar
adları ve değer biçimi hiçbir sayfada yok. Yani devir notundaki 12. başarısızlığın
(`_POINT_MUTATION` küçük harf nükleotit) düzeltme hedefi de henüz bilinmiyor:
`rrs_a1401g` mi gelecek, `r.1401a>g` mı, ölçülmeden belli değil.

## Bunu kapatmak için gereken tek şey

Ayrı bir ortam kurup iki komut çalıştırmak:

```
tb-profiler profile --help        # --fasta var mı?
tb-profiler update_tbdb           # veritabanı; boyutu belgelenmemiş
```

Sonra 24 genomluk örnekte bir koşu ve gerçek bir `results/<prefix>.results.json`.
Kurulum onayı bekliyor.

---

# Ek 2: Ortamı yeniden kurmanın gizli maliyeti (kuru çözümleme)

Güncellenen devir notu 0. adım olarak "Snakemake'i kalıcı bir yere, tercihen
`amrml-bio`'ya kur" diyor. Bu da kurulum yapılmadan yoklandı.

## `amrml-bio`'da Python yok

61 paket, hepsi biyoinformatik aracı ve Perl bağımlılıkları — `python` girdisi **yok**.
Bu yüzden Snakemake kurmak hiçbir şeyi düşürmüyor, 88 yeni paket ekliyor. Yani
bağımlılık açısından 0. adım güvenli.

## Ama sürüm sabitlenmezse boru hattının motoru değişir

| komut | seçilen |
|---|---|
| `conda install -n amrml-bio ... snakemake` | **snakemake 9.27.2** + python 3.14.11 |
| `conda install -n amrml-bio ... 'snakemake=8.30.0'` | **snakemake 8.30.0** + python 3.12.16 |

Dört koşunun hepsi 8.30.0 ile yapıldı. 9.x ana sürüm atlaması; sabitlenmeden
kurulursa, proje kanıt tabanının tamamını üreten iş akışı motoru sessizce değişir.
8.30.0 pini temiz çözülüyor: çakışma yok, düşürme yok.

> **Kural.** `snakemake` değil, `snakemake=8.30.0` kur.

## Daha ciddisi: dört koşunun bilimsel yığını artık bu makinede yok

Bozulan `smvenv`'in sürümleri yalnızca `handoff.md`'de bir not olarak duruyor.
Bugün makinede bulunan tek alternatif `/opt/anaconda3` (base), ve **her paketi daha
eski**:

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

185 test base'in `pytest`'iyle geçiyor, ama testler artefakt sayılarını okuyor —
modeli yeniden eğitmiyorlar. Testlerin geçmesi yığının eşdeğer olduğunu göstermez.

> **Tekrar deneme.** "Snakemake'i kur" tek satırlık bir iş değil. Dört koşunun
> yığını bu makinede artık hiçbir yerde yok; yalnızca bir notta yazılı sürüm
> numaraları olarak var. Yeniden kurarken `environment.yml`'nin bu sürümleri
> gerçekten sabitleyip sabitlemediği kontrol edilmeli, yoksa bir sonraki koşu
> öncekilerle karşılaştırılamaz.

## Devir notunun 1. adımı hâlâ yanlış

Güncellenen not 1. adımda "TB-Profiler'ı `amrml-bio`'ya kurmayı dene" demeye devam
ediyor. Ek 1'de ölçüldüğü gibi bu, `ncbi-amrfinderplus`'ı 4.2.22'den 4.2.7'ye ve
`mash`'i başka bir derlemeye düşürür. 0. ve 1. adımın ikisi de `amrml-bio`'yu
hedeflediği için, sırayla uygulanırsa hasar birikir.

> TB-Profiler ayrı bir ortama (`amrml-tb`) kurulmalı. Snakemake `amrml-bio`'ya
> girebilir, ama `=8.30.0` pini ile.

---

# Ek 3: TB-Profiler kuruldu ve koştu — plan üç yerde daha yanlışmış

2026-12-24. `conda create -n amrml-tb -c conda-forge -c bioconda tb-profiler -y`
→ 168 paket, tb-profiler 7.0.1, minimap2 2.31, bwa 0.7.19, samtools 1.21,
bcftools 1.21, freebayes 1.3.10, delly 1.3.3, python 3.12.15.

`amrml-bio` doğrulandı, **hiç bozulmadı**: `ncbi-amrfinderplus 4.2.22`,
`mash 2.3 h62e72df_11`, `snakemake 8.30.0`, `pandas 3.1.2 pypi_0`,
`scikit-learn 1.10.0`, ve `amrfinder -l` hâlâ `2026-10-29.1` veritabanını buluyor.
Ayrı ortam kararı tuttu.

## 1. `--fasta` VAR. Engel diye yazdığım şey yokmuş.

```
$ tb-profiler profile --help
Input Options:
  --read1, -1 READ1     First read file
  --read2, -2 READ2     Second read file
  --bam, -a BAM         BAM file
  --fasta, -f FASTA     Fasta file          <-- belgelerde hiç geçmiyor
  --vcf, -v VCF         VCF file
```

Ek 1'de "planda olmayan yeni engel: girdi biçimi … bağımlılık sorusundan daha sert
bir engel olabilir" diye yazmıştım. **Yanlıştı.** Belgeler eksikti, araç değil.
SRA'dan yüzlerce GB ham okuma indirme senaryosu gereksiz.

Ölçülen hız: tek genom **8,45 sn**; 23 genom ardışık **2 dk 19 sn** (≈6 sn/genom).
750 genom için ≈1,3–1,8 saat tek iş parçacığıyla — AMRFinderPlus'ın *S. aureus*'ta
genom başına 15,4 sn'sinden hızlı.

Çıktılar: `results/<prefix>.results.json` ve `vcf/<prefix>.vcf.gz`.

## 2. Veritabanı paketle birlikte geliyor. `update_tbdb` gerekmiyor.

```
$ tb-profiler list_db
who_v3  618cf0ff  jodyphelan  Wed Mar 11 19:33:35 2026 +0100
        /opt/anaconda3/envs/amrml-tb/share/tbprofiler/who_v3
```

68 MB, `--db who_v3` varsayılan. **`update_tbdb` bilerek çalıştırılmadı:** paketle
gelen sürüm bir commit'e sabitlenmiş (`618cf0ff`), `update_tbdb` ise GitHub'dan
hareketli bir hedef çeker. Bu depoda her şeyi sabitlediğimiz için paketle geleni
kullanmak doğru varsayılan; güncellemek istenirse sürüm önce not edilmeli.

## 3. Mutasyon biçimi HGVS — 12. başarısızlığın reçetesi yanlış hedefe nişan alıyor

Devir notu "`_POINT_MUTATION`'ı küçük harf nükleotit değişimlerini (`rrs_a1401g`)
kabul edecek şekilde genişlet" diyor. **TB-Profiler böyle bir dize hiç üretmiyor.**
Gerçek çıktı iki ayrı alan:

```json
{ "gene_name": "rpoB",
  "nucleotide_change": "c.1349C>T",
  "protein_change":    "p.Ser450Leu",
  "type": "missense_variant" }
```

Promotör varyantlarında `protein_change` **boş**:

```json
{ "gene_name": "eis", "nucleotide_change": "c.-10G>A",
  "protein_change": "", "type": "upstream_gene_variant" }
```

Yani yapılacak iş bir regex genişletmesi değil, bir **HGVS → `gen_DEĞİŞİM`
normalleştiricisi**: `p.Ser450Leu` → `S450L` (üç harfli aminoasit kodlarını tek
harfe çevirmek gerekiyor), `protein_change` boşsa nükleotit biçimine düşmek.
Bu, devir notunun tarif ettiğinden daha büyük bir iş ve regex'e hiç dokunmayabilir.

## 4. İlaç adı yine ters: TB-Profiler `rifampicin` diyor

BV-BRC'de `rifampin` (`rifampicin` → 0 satır, 2. başarısızlık). TB-Profiler'ın
`drug_resistance_interpretation` listesinde ise **`rifampicin`**. Tam tersi.
Config'in iki yazımı birden taşıması gerekiyor; birini diğerinin yerine kullanmak
sessizce boş sonuç verir.

Kapsanan 21 ilaç: rifampicin, rifapentine, isoniazid, ethambutol, pyrazinamide,
moxifloxacin, levofloxacin, bedaquiline, delamanid, pretomanid, linezolid,
streptomycin, amikacin, kanamycin, capreomycin, clofazimine, ethionamide,
prothionamide, para-aminosalicylic_acid, cycloserine, terizidone.

## 5. Pozitif kontrolün hedefi bulunuyor

24 genomun 55 `dr_variants` kaydı içinde `rpoB p.Ser450Leu` var — rifampin
direncinin kanonik mekanizması. Ayrıca `katG p.Ser315Thr`, `rpsL p.Lys43Arg`,
`embB p.Met306Val`. Yani boru hattının önüne konacak sinyal gerçekten orada.

Her varyanta ilaç bazında WHO v3 güven etiketi iliştirilmiş
(`Assoc w R`, `Not assoc w R`, `Uncertain significance`). Bu, diğer dört türde elle
küratörlenen `known_genes` listesinin yerine geçebilecek **hazır ve kaynaklı** bir
determinant listesi — elle liste yazmanın iki kez hataya (`grlA`/`grlB`, *E. coli*
organizma adı) yol açtığı düşünülürse önemli bir kazanç.

## 6. Soy çağrısı çalışıyor, ama boşluk veriyor

24 genomun soy dağılımı: Euro-American 11, East-Asian 9, Indo-Oceanic 1,
East-African-Indian 1, **M.orygis 1**, ve **çağrı yapılamayan 1**.

İki uyarı:

- **Koleksiyon tek tür değil.** `1733.3541` *M. orygis* (La3) çıktı — MTBC üyesi ama
  *M. tuberculosis sensu stricto* değil. BV-BRC onu "Mycobacterium tuberculosis"
  diye adlandırıyor. Tam koleksiyonda bunun ne kadar yaygın olduğu **ölçülmedi**.
- **`1773.27830` hiç soy çağrısı almadı** (`main_lineage` boş) ve 228 `other_variants`
  taşıyor — diğerleri 20–107 arasında. Muhtemelen kötü ya da karışık bir montaj.
  Yani soy etiketi `clusters.tsv` için kaynak yapılacaksa eksik değer politikası
  gerekiyor; Mash eşiğinin aksine soy çağrısı boş dönebiliyor.

`drtype` dağılımı: Susceptible 10, MDR-TB 6, HR-TB 3, Pre-XDR-TB 3, RR-TB 1,
Other 1. Önceki oturum bu 24 genomu "12 R / 12 S" diye indirmişti; genotip temelli
çağrı 10/14 veriyor, yani fenotip etiketiyle birebir örtüşmüyor — zaten beklenen,
ama "12/12" diye anılmamalı.

## Ölçülmeyenler

- JSON şemasının `schema_version` 1.0.0 dışındaki sürümlerde nasıl değiştiği.
- Tam koleksiyonda *M. tuberculosis* dışı MTBC üyelerinin oranı.
- Soy çağrısının kaç genomda boş döndüğü (24'te 1, ama bu örneklem değil).
- `--db who_v3` dışındaki panellerin ne verdiği.
