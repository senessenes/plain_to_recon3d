# Deney raporu (eski README)

> Bu dosya 2 Ocak 2027'ye kadar README idi. Deneyleri, ölçümleri ve eski sürüm notlarını saklar. Kullanım için: [README](../README.md).

Sadece **bileşik adı** verildiğinde (moleküler formül, kütle veya dış veritabanı ID'si olmadan) ilgili bileşiğin **Recon3D** metabolik ağındaki en olası karşılığını bulan, son kullanıcı bilgisayarlarında lokal olarak çalışabilecek şekilde tasarlanmış 3 aşamalı uzlaştırma (reconciliation) prototipi ve deney raporu.

## Kurulum

Python 3.14 ile test edildi. GPU isteğe bağlı; GPU yoksa komutlara `--device cpu` ekleyin.

```bash
git clone https://github.com/senessenes/plain_to_recon3d.git
cd plain_to_recon3d
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/hf auth login     # private model deposu için, bir kez
```

- Sadece CPU ile çalışacaksanız, daha küçük olan CPU sürümü torch'u önce kurabilirsiniz: `.venv/bin/pip install torch==2.16.0 --index-url https://download.pytorch.org/whl/cpu`.
- Model ağırlıkları (~420 MB CE + ~420 MB SapBERT) ilk çalıştırmada indirilir.
- **KEGG verisi repoda yok.** `data/kegg_compounds.tsv` ve ondan üretilen eğitim dosyaları (`data/ce_*.jsonl`) git'e konmuyor. KEGG'in telif hakkı Kanehisa Laboratories'e ait ve REST API'si yalnızca akademik kullanıcıların akademik kullanımı için sunuluyor. Bu dosyalar yalnızca modeli yeniden eğitmek ve tarihsel sentetik test setini yeniden üretmek için gerekli; `reconcile.py` ve gerçek veri değerlendirmeleri bunlara ihtiyaç duymaz. KEGG koşulları kullanımınıza izin veriyorsa şu komutla indirebilirsiniz: `.venv/bin/python scripts/data/fetch_kegg_compounds.py`. KEGG sürekli güncellendiği için yeni bir indirme, yayınlanan modelin eğitildiği kopyadan (19.713 bileşik) farklı olabilir.

## Hızlı Kullanım (`reconcile.py`)

**Modeller:** Model ağırlıkları git deposunda değil.
- Eğitilmiş CE (`models/ce_listwise_v2`, 418 MB) private Hugging Face deposu [`lalettayin48/plain-to-recon-ce`](https://huggingface.co/lalettayin48/plain-to-recon-ce) üzerinde, kalibratörle eşleşen commit'e sabitlenmiş durumda.
- SapBERT, herkese açık `cambridgeltl/SapBERT-from-PubMedBERT-fulltext` modelinden geliyor.
- Klasörler yoksa ilk çalıştırmada ikisi de otomatik indirilir. Private depo için önce bir kez `.venv/bin/hf auth login` ile depoya erişimi olan bir hesapla giriş yapın (ya da `HF_TOKEN` ortam değişkenini ayarlayın).

```bash
# Adları doğrudan ver
.venv/bin/python reconcile.py --names "Palmitoyl-CoA" "Grape sugar" "2,5-Diaminovaleric acid" "Caffeine"

# CSV/TSV (başlıklı; --column ile sütun seç, varsayılan ilk sütun) veya .txt (satır başına bir ad)
.venv/bin/python reconcile.py metabolitler.csv --column name -o eslesmeler.csv
.venv/bin/python reconcile.py adlar.txt -o eslesmeler.tsv --device cpu

# REVIEW'lu mod: emin olunmayan eşleşmeler REVIEW olarak işaretlenir (daha az eşleşme, daha az yanlış)
.venv/bin/python reconcile.py metabolitler.csv --review -o eslesmeler.csv

# Claude'un elle yazdığı adları da kullan (varsayılan: kapalı; bir uzman kontrol etmedi)
.venv/bin/python reconcile.py metabolitler.csv --claude-names -o eslesmeler.csv

# Yalnızca BiGG'deki Recon3D'de ara (2.797 bileşik; sonuçları BiGG modelinde kullanacaksanız)
.venv/bin/python reconcile.py metabolitler.csv --recon bigg -o eslesmeler.csv
```

> **2 Ocak 2027:** Aday listesi **Recon3D 3.01**'i kapsıyor: BiGG sürümündeki 2.797 bileşiğe yalnızca 3.01'de olan 1.273 bileşik eklendi (TMAO, ADMA, indoksil sülfat…). Her ad önce eski listede karara bağlanır. Yeni bir bileşik ancak ad onu doğruluyorsa ya da eski liste cevapsız kalıyorsa seçilir; sözlükte olmayan adlarda ayrıca en az 0,90 olasılık aranır. Çıktının `recon3d_version` sütunu `3.01 only` diyorsa o kod BiGG modelinde yoktur. Eski davranış: `--recon bigg`. Ayrıntı ve ölçümler: [yenilikler.md](../yenilikler.md).

> **22 Aralık 2026:** Sözlük genişletildi (29 Aralık'tan beri varsayılan v4: 2.797 metabolitin hepsi kodu ve Recon3D adıyla, 2.163'ü ek adlarla) ve REVIEW'suz mod eklendi. **29 Aralık'tan beri varsayılan REVIEW'suz mod**; eski davranış için `--review` yazın. Güncel sonuçlar, test setlerinin kaynakları ve sınırlar: [yenilikler.md](../yenilikler.md). Aşağıdaki bölümlerdeki sayılar eski sözlükle (v1) ölçüldü; `--dictionary v1` ile yeniden üretilebilir.

**Varsayılan mod (REVIEW'suz):** Her ad `MATCHED` ya da `UNMATCHED` olur. `review_reasons` boşsa eşleşme onaylıdır, doluysa modelin tahminidir. Sözlükte olmayan adlar için sınır `--t-model` (varsayılan 0.50). Etiketli 5.543 adda %92,5 eşleşti, bunların %97,9'u doğru; REVIEW'lu modda onaylı eşleşmeler %86,7 ve %99,6. Recon3D'de karşılığı olmayan adlarda bu mod daha çok yanlış eşleşme verir; yanlışın pahalı olduğu işlerde `--review` kullanın.

**Recon3D kodları da girdi olabilir:** `ala__D` ya da `ala__D_c` yazarsanız D-Alanine bulunur. Kod, Recon3D'deki gibi birebir yazılmalı (büyük/küçük harf dahil): `NAC` N-asetil-sisteine, `nac` nikotinata gider. `--method hungarian`, `--no-name-check`, `--no-chebi` ve eski sözlüklerde (`--dictionary v1`–`v3`) bu kural çalışmaz.

**REVIEW'lu mod** (`--review`, Python'da `rec.match(adlar, review=True)`) **üç durum verir** (`review_policy.py` + `name_evidence.py`, Bölüm 5g ve 5i):

| Durum | Anlamı | Tek adlarda beklenen pay |
|---|---|---|
| `AUTO` | Yazılan ad önerilen metabolitin bilinen adı → kabul | %72–88; etiketle uyum %98.6–99.5, elle incelemede açık yanlış bulunmadı (5i) |
| `REVIEW` | Önerilen eşleşme küratör onayı bekliyor; `review_reasons` nedenini söyler | %9–19; sözlükte olmayan adlarda %28–44 |
| `UNMATCHED` | Hiçbir aday τ = 0.25'e ulaşmıyor → büyük olasılıkla Recon3D'de yok | %3–9 |

İnceleme nedenleri:
- `low_confidence`: P < 0.60.
- `name_not_in_dictionary`: Ad sözlüklerin hiçbirinde geçmiyor; öneri yalnızca modelin benzerlik tahmini.
- `name_of_another_compound`: Ad sözlükte başka bir bileşiğe ait (`Lys-Glu` ≠ Lys-Glu-Glu, `D-Lysine` ≠ L-Lysine). Çoğu zaman doğru karar `NONE`'dır.
- `name_shared_with:<id>`: Ad birden fazla Recon3D metabolitine uyuyor (`Caproic acid`: `caproic` / `hxa`).
- `code_also_a_name:<id>`: Yazılan, bir Recon3D kodu ama başka bir bileşiğin de adı ya da kısaltması (`nac`: nikotinatın kodu, N-asetil-sisteinin kısaltması). `<id>` öteki metabolit; `ChEBI` ise bileşik ChEBI'de.
- `isomer_not_stated_in_recon`: Ad cis/trans belirtiyor, Recon3D kaydı belirtmiyor.
- `related_dictionary_name`: Model uygun bir şey bulamadı; ChEBI adı bu metabolite gevşek biçimde bağlıyor.
- `one_of_the_listed_isomers`: Ad birkaç izomeri birlikte sayıyor (`sphingomyelin (d18:1/14:0, d16:1/16:0)`); önerilen kayıt bunlardan biri. Lipit adımı açıkken (varsayılan) etiketi `ONE_OF_SEVERAL` olur ve kesin eşleşme sayılmaz.
- `only_lipid_class_in_recon:<id>`: Ad yağ asidi zincirini söylüyor, Recon3D'de ise yalnızca bütün sınıfın kaydı var (`ceramide (d18:1/20:0)` → "Ceramide"). Varsayılan modda `UNMATCHED` olur.
- `lipid_not_in_recon`: Karnitin ya da yağ asidi adı okundu, ama Recon3D'de bu zincirin kaydı yok (`3-hydroxyhexanoylcarnitine`).
- `formula_differs`: Adın parçalarından çıkan formül, önerilen kaydınkinden farklı (`leucylglutamine` ≠ Leucyl-glycine). Varsayılan modda `UNMATCHED` olur.
- `other_isomer`: Ad başka bir izomeri söylüyor (`allo-threonine` ≠ L-Threonine). Varsayılan modda `UNMATCHED` olur.
- `possible_typo:<id'ler>`: Ad hiçbir sözlükte yok, ama bir harf farkla bu metabolit(ler)in adı.
- `same_formula_alternative:<id>`: İlk 3'te aynı formüllü (H hariç) başka bir aday P ≥ 0.03 ile var. Bu durum Recon3D kopyalarını (`hxa` / `caproic`), D/L çiftlerini ve konum izomerlerini (`2pg` / `3pg`) kapsar.
- `several_names_in_query`: Hücre `A;B;C` / `A|B|C` biçiminde bir aday listesi (hedefsiz MS anotasyonu).
- `candidate_list_recon_hits:<id1>,<id2>`: Listedeki parçalar birden fazla farklı Recon3D metabolitine gidiyor.

Eşik `--t-auto` ile değiştirilebilir.

**Varsayılan modda** AUTO olanlar `MATCHED` olur; REVIEW olanlar nedenine göre `MATCHED` ya da `UNMATCHED` olur (`review_policy.accept_without_review`).

Çıktı sütunları: `query, status, base_id, recon_name, probability, p_none, review_reasons, source, decision, note, list_parts, recon3d_version, alt1_base_id, alt1_name, alt1_probability, …`.
- `probability`: Kalibre edilmiş "bu eşleşme doğru" olasılığı.
- `p_none`: "Hiçbir aday doğru değil" olasılığı.
- `source`: Sonucun kaynağı; `model`, `dictionary` ya da `curated`. `dictionary`: ad tam olarak tek bir Recon3D metabolitinin adı ya da kodu olduğu için model emin olmasa da (veya başka aday önerse de) o metabolit seçildi; `probability` yine modelin kendi tahminidir ve düşük olabilir.
- `recon3d_version`: `BiGG and 3.01` ya da `3.01 only` (kod BiGG'deki Recon3D modelinde yok).
- `list_parts`: Yalnızca aday listesi hücrelerinde dolu. Her parçanın eşleşmesini gösterir; örnek: `Thalidomide -> - | Thymidine -> thymd 1.00 | Telbivudine -> -`.

**Aday listeleri** (`Thalidomide;Thymidine;Telbivudine`): Hücre parçalara ayrılır ve her parça ayrı eşleştirilir. Hiçbir parça Recon3D'de değilse sonuç `UNMATCHED` olur. Aksi halde en olası Recon3D eşleşmesi önerilir; parçaların bulduğu tüm Recon3D metabolitleri alternatif olarak listelenir. Bu hücreler REVIEW'lu modda hiçbir zaman `AUTO` olmaz, çünkü belirsizlik araştırmacının anotasyonunun kendisinde. Varsayılan modda en iyi eşleşen parça seçilir.

**Küratör kararları (`curation.py`):**
1. `--review` ile alınan çıktı dosyasında `REVIEW` satırlarının (varsayılan modda `review_reasons` dolu olanların) `decision` sütununu doldurun: bir Recon3D base id'si ya da Recon3D'de yoksa `NONE`. İsterseniz `note` sütununa not ekleyin. Bir `AUTO` satırına karar yazmak modeli de geçersiz kılar.
2. Kararları kaydedin:
   ```bash
   .venv/bin/python reconcile.py --import-decisions eslesmeler.csv
   ```
   Kararlar `curation/decisions.tsv` dosyasına eklenir. Geçersiz id'ler uyarıyla atlanır.
3. Sonraki çalıştırmalarda aynı ad (büyük/küçük harf ve boşluk farkı gözetmeden; `(+)` / `(-)` gibi işaretler ayrı tutulur) bu kararla gelir: `source=curated`; `NONE` kararı `UNMATCHED` olarak döner. `--no-curation` kararları yok sayar.

Biriken kararlar ileride kalibratörü gerçek veriyle yeniden eğitmek için etiketli veri olarak da kullanılabilir.

```python
from reconcile import Reconciler
rec = Reconciler()                    # models/calibrator_ce_listwise_v2.json + models/ce_listwise_v2
for r in rec.match(["NADH", "Dextrose", "Sildenafil"]):
    print(r.status, r.query, r.base_id, round(r.probability, 2), r.review_reasons, [a.base_id for a in r.alternatives])
```

- **Yöntem:** Varsayılan `--method greedy` (her ad bağımsız; olasılık ≥ `tau` ise bir eşleşme önerilir, durumu yukarıdaki politika belirler). `--method hungarian` hiçbir Recon3D metabolitini iki ada vermez; yalnızca her adın farklı bir bileşik olduğu biliniyorsa kullanın — aynı bileşiğin ikinci adlarının ~%60'ını kaybeder.
- **Ad kontrolü:** `--no-name-check` kapatır; daha çok `AUTO`, ama daha çok yanlış eşleşme (Bölüm 5i).
- **Eşikler:** `tau = 0.25` UNMATCHED sınırıdır (dev'de seçildi, kalibratör dosyasında saklı). `--t-auto 0.60` AUTO sınırıdır (gerçek veride seçildi).
- **Örnek çıktı (`--review` ile):**
  - AUTO: `Grape sugar → glc__D (0.98)`, `C16:0-CoA → pmtcoa (0.99)`.
  - REVIEW: `NIACIN → ncam <name_shared_with:nac>`, `Alpha-Aminobutyric Acid → 4abut <name_of_another_compound>`, `Glucose (or isomer) → glc__D <name_not_in_dictionary>`.
  - UNMATCHED: `Caffeine`, `Sildenafil` (Recon3D'de yok, `p_none` ≈ 1.0).
- **Hız (ölçülen, küçük listeler):** Model yükleme ~4 s, ilk eşleştirmede ChEBI adlarını okumak ~6 s; eşleştirme GPU'da ~0.1 s/ad, CPU'da ~0.6 s/ad (CPU'da her ad için 20 cross-encoder çifti baskın; ONNX INT8 dönüşümü yol haritasında).
- **Beklenen başarım (gerçek MetaboLights adları, Bölüm 5c–5e):** tek bileşik adlarında Top-1 %87–94, eşleştirilenlerin %93–97'si doğru (ilk set %94.2; yaygın adları içermeyen bağımsız set %87.6). Ad sözlükte yoksa Top-1 %82–89. `A;B;C` biçimindeki aday listeleri parça parça eşlenir; `--review` ile her zaman `REVIEW` olur (Bölüm 5h).
- **Bozuk karakter filtresi (`input_filter.py`):** Dışa aktarırken `,` yerine `_`, `'` yerine `^` gelmiş adlar otomatik okunur: `2_3-Dihydroxybutanoic acid` → `2,3-…`, `2_2^-Bipyridine` → `2,2'-…`. Bu karakterlerin gerçekten kastedildiği yerlere dokunulmaz: lipit zincirleri (`TG(16:0_18:1_18:2)`), Recon3D id'leri (`glc__D`), üst simgeler (`0^{2,7}`). Çıktıda ad yazıldığı gibi kalır. Bir dosyada nelerin değişeceğini görmek için: `.venv/bin/python -m plain_to_recon.input_filter dosya.csv`.
- **Ad temizleme:** GC-MS türev adları (`Glycine, 3TMS`), m/z–RT ekleri ve `Leu-Leu` gibi peptit kodları otomatik temizlenir; D/L belirtilmemiş adlarda biyolojik form (L-amino asit, D-şeker) seçilir. Kapatmak için `--no-query-rules`.

---

## 1. Problem ve Recon3D Veri Gerçekleri

BiGG veritabanından indirilen `Recon3D.json` incelendiğinde projenin mimarisini doğrudan belirleyen 3 gerçek ortaya çıktı:

- **Kompartman Tekilleştirme:** Recon3D'de 5.835 kompartmanlı kayıt (`_c`, `_m`, `_e` vb.) bulunuyor; kompartmanlar soyulduğunda **2.797 benzersiz temel metabolit** kalıyor.
- **Eksik Dış Anotasyonlar:** Bu 2.797 metabolitin **1.681'inde (%60.1)** en az bir dış veritabanı ID'si (MetaNetX, ChEBI, HMDB, KEGG, BioCyc) varken, **1.116'sında (%39.9)** hiçbir dış veritabanı bağlantısı yok (`NO-DB` — özellikle açil-CoA'lar, karnitinler, lipitler, glikanlar ve konjugatlar).
- **İsim Gürültüsü:** Recon3D isimlerinin kendisinde gömülü formüller (`1 3 Diaminopropane C3H12N2`), tekrarlı ifadeler (`H2O H2O`), organizma ekleri (`Homo Sapiens`) ve yazım hataları (`24R,25-Dihyoxyvitamin D2`) yer alıyor.

---

## 2. Bağımsız Test Kıstası (`data/test_1000.csv`)

Modelin kendi kurallarını ezberlemeden gerçek dünya performansını ölçmek için **1.000 benzersiz Recon3D metabolitinden** oluşan, eğitim verisinden ayrık bir test seti oluşturuldu (`build_test_dataset.py`).

> ⚠️ **Düzeltme (2026-12-21):** Bu set "sıfır sızıntı" değildir: (1) tüm hiperparametreler ve `tau` bu sete bakılarak seçildi; (2) ChEBI sinonim tablosu KEGG adlarını içerdiği için `kegg_real_diff` sorgularının 496/530'u sözlükte birebir bulunuyor; (3) `nodb_perturbed` sorguları CE eğitim artırmasıyla aynı bozulma üretecinden geliyor. Güncel ve dürüst sayılar için **Bölüm 5b**'ye bakın.

| Kategori | Adet | Açıklama |
|---|---:|---|
| `kegg_real_diff` | 530 | KEGG'den çekilen ve Recon3D'deki adından **gerçekten farklı** dış sinonimler (örn. `2,5-Diaminovaleric acid → Ornithine`, `5-Methyluracil → Thymine`, `Spinacene → Squalene`) |
| `kegg_real_same` | 70 | KEGG'de Recon3D ile aynı adı taşıyan bileşikler |
| `nodb_perturbed` | 400 | Dış DB kaydı **olmayan (`NO-DB`)** Recon3D metabolitleri üzerinde gerçekçi bozulmalar (yazım hatası, Yunan harfleri, `-ate`/`-ic acid`, tuz ekleri, `CoA`/`CoA-SH`, stereokimya düşürme, tire/boşluk değişimleri) |
| **Açık-Dünya Stres Testi** | +200 | Recon3D'de **bulunmayan** 200 rastgele KEGG bileşiği (sistemin olmayan bileşikleri reddetme becerisini ölçmek için) |

---

## 3. Nihai 3 Aşamalı Mimari

```mermaid
flowchart LR
    Q["Sorgu Bileşik Adları (N)"] --> S1A["Sparse: Çoklu k-mer + 1. Önlem + ChEBI Sinonim (308 KB) + Tür Ödül/Ceza"]
    Q --> S1B["Dense: SapBERT Bi-Encoder (Recon3D 4 MB fp16 cache)"]
    S1A --> M["Interleaved Birleşim (2 Dense : 1 Sparse, K=20)"]
    S1B --> M
    M --> S2["Stage 2: Listwise Cross-Encoder + Kalibratör (adaylar + 'hiçbiri')"]
    S2 --> S3["Stage 3: Eşik + Ad Kontrolü (Recon3D ve ChEBI adları)"]
    S3 --> OUT["MATCHED / UNMATCHED (--review ile AUTO / REVIEW / UNMATCHED)"]
```

- **Aşama 1 (Ön Filtre — `stage1_hybrid.py`):** Çoklu k-mer (`k = 2, 3, 4`, TF-IDF ağırlıklı ters indeks) + kimyasal varyant genişletme + 308 KB offline ChEBI sinonim katmanı + kimyasal tür ödül/cezası + `SapBERT` Bi-Encoder. İki liste **2 Dense : 1 Sparse** dönüşümlü birleşimle top-20 aday üretir.
- **Aşama 2 (Karmaşık Puanlayıcı — `train_ce_listwise.py`, `stage3_assigner.py`):** Anlamlı BiGG ID'leri ve güçlü eşleşen sinonimleri görerek puanlama yapan **Listwise Cross-Encoder**, çıktıları `ListwiseNullCalibrator` ile her ad için "hiçbiri" seçeneğini de içeren gerçek olasılıklara kalibre edilir (Bölüm 5b).
- **Aşama 3 (Karar — `review_policy.py`, `name_evidence.py`):** En olası aday eşik ve ad kontrolünden geçerse `AUTO`, geçmezse `REVIEW`, eşik altındaysa `UNMATCHED` olur. Varsayılan mod REVIEW'ları nedenine göre `MATCHED` ya da `UNMATCHED` yapar. Küratör kararları hepsinin önündedir. `--method hungarian` ile adlar 1'e-1 atanabilir (`stage3_assigner.py`).

---

## 4. Geliştirme Günlüğü: Neler Çalıştı, Neler Çalışmadı?

### Deney 1 — Çoklu k-mer ve 1. Önlem (Kural Tabanlı Kimyasal Genişletme)
- **Çalışanlar:**
  - Recon3D adlarındaki gürültüleri temizlemek (`recon_loader.py`) ve parantez içi lipit etiketlerini soyup ayrı varyant olarak indekslemek (`Hexadecanoate (n-C16:0) → hexadecanoate → palmitate / palmitic acid`).
  - `-ic acid ↔ -ate`, `CoA ↔ Coenzyme A`, `keto ↔ oxo`, `pyrophosphate ↔ diphosphate`, Yunan harfleri ve tuz soyma kuralları.
  - Bu katman tek başına `nodb_perturbed` grubunda **%99.8 R@10** sağladı.
- **Çalışmayanlar ve Düzeltmeler:**
  - *Sorun:* Yağ asidi köklerini (`ole`, `palmit`) basit alt-string değişimiyle eşleştirmek `linolenoyl` içinde `ole`, `palmito-7,10-dienoyl` içinde `palmit` yakalayarak yanlış `C18:1` / `C16:0` çakışmaları yarattı.
  - *Çözüm:* Katı kelime-başlangıcı regex sınırları (`\b`) ve yalnızca sübstitüentsiz yağ asidi CoA/karnitinleri için `C16:0` kısaltması üretme kuralı getirildi.
  - *Sorun:* `dihydroxy` kelimesi `dihydro` regex'ini tetikleyerek `24R,25-Dihydroxyvitamin D2` sorgusunu yanlış cezalandırdı.
  - *Çözüm:* Negatif lookahead `(?:di|tetra)hydro(?!xy)` ile düzeltildi.

### Deney 2 — Kimyasal Tür Ödül/Cezası (`chem_markers.py`)
- **Çalışanlar:**
  - **Tier 1 (Ana tür/konjugat: `coa`, `carnitine`, `sulfate`, `glucuronide`, `mono/di/tri/bisphosphate`, `nad`/`nadp`/`reduced`):** `kegg_real_diff` R@1'i **%49.6 → %53.2 (+3.6 puan)** yükseltti; `NADPH` vs `NADP`/`NADH`/`NAD` ve `D-Glucose` vs `UDPglucose` gibi tuzakları temizledi.
- **Çalışmayanlar ve Düzeltmeler:**
  - *Sorun:* **Tier 2 cezası (`-0.14`: `amino`, `methyl`, `hydroxy`, `deoxy`)** fazla sertti. Sorgu IUPAC adıyla gelip Recon3D yaygın ad kullandığında (`5-Methyluracil → Thymine`) doğru adayı cezalandırıp Top-10 dışına itti (`ALL R@10: 84.5% → 83.4%`).
  - *Çözüm:* Tier 2 cezasını `-0.04`'e indirip **Hibrit (ilk 7 aday ödül/ceza + 3 garanti saf k-mer slotu)** yapıya geçildi → `ALL R@10` **%85.1**, `nodb_perturbed` R@10 **%100.0** oldu.

### Deney 3 — `SapBERT` Bi-Encoder Ekleme ve `K = 10 / 15 / 20`
- **Çalışanlar:**
  - Hiç fine-tune edilmemiş (zero-shot) `cambridgeltl/SapBERT-from-PubMedBERT-fulltext`, `kegg_real_diff` R@10'u **%69.8 → %85.5 (+15.7 puan)** sıçrattı.
  - Tüm 2.797 Recon3D metabolitinin önceden hesaplanmış `fp16` embedding matrisi sadece **~4 MB**.
- **Çalışmayanlar / Beklenmeyen Bulgu:**
  - *Sorun:* RRF (Reciprocal Rank Fusion) ve doğrusal skor füzyonu, her iki listede birden yer alan adayları öne çektiği için yalnızca Dense'in (IUPAC sinonim) veya yalnızca Sparse'in (yazım hatası) bulduğu eşsiz adayları alt sıralara itti.
  - *Çözüm:* Aday üretiminde amaç sıralama değil **maksimum Recall** olduğundan **`Interleaved (2 Dense : 1 Sparse)`** birleşimine geçildi: **R@10 = %93.2**, **R@15 = %94.1**, **R@20 = %95.3**, **R@30 = %96.4**.

### Deney 4 — Cross-Encoder Eğitimi (3 İterasyon)
1. **İterasyon 1 — İlk BCE Eğitimi (`models/ce_best`):**
   - *Çalışan:* `nodb_perturbed` R@1'i **%91.8 → %93.5**'e çıkardı.
   - *Çalışmayan (Catastrophic Forgetting):* Recon3D'deki KEGG kayıtlarının çoğu test setine ayrıldığı için eğitim verisindeki pozitiflerin **%96.4'ü** string bozulması, yalnızca **%3.6'sı** gerçek semantik sinonimdi. Model `SapBERT`'in önceden bildiği semantik sinonimleri kısmen unuttu (`kegg_real_diff` R@1: `61.3% → 51.9%`).
2. **İterasyon 2 — Semantik Dengeleme (`models/ce_balanced`):**
   - *Çözüm:* Test setindeki 651 KEGG ID'si ve tüm test adları kesinlikle dışarıda bırakılarak `kegg_compounds.tsv`'deki ~8.200 bağımsız bileşikten gerçek semantik sinonim çiftleri eklendi (**73.740 çift: %50.7 semantik / %49.3 Recon3D varyasyonu**).
   - *Sonuç:* `CE + Stage 1 Füzyon` ile `ALL R@1` **%78.1**, `MRR` **0.832**, `nodb_perturbed` R@1 **%94.5** oldu.
3. **İterasyon 3 — Listwise (InfoNCE) + BiGG ID (`models/ce_listwise`):**
   - *Hata Analizinde Yakalanan Sorunlar:* Bağımsız BCE ile eğitilen model, uzun IUPAC sorgularına karşılık `DCDP`, `DADP`, `UMP`, `CDP` gibi kısa kısaltmalara aşırı yüksek skor veriyordu (*shortcut bias*; birebir aynı `2',3'-Cyclic UMP` bile `DCDP`'ye yeniliyordu). Ayrıca aday metninde `base_id` (`nadh`) olmadığı için `NADH` sorgusu `nad` ile karışıyordu.
   - *Çözüm:* 1 pozitif + 7 zor negatif (kısa kısaltma decoy'ları dahil) gruplar üzerinde **Listwise Cross-Entropy + 0.35 BCE** eğitimi (`train_ce_listwise.py`) ve anlamlı BiGG ID eklemesi (`format_candidate_text`) → Greedy Top-1 **%79.8**'e yükseldi.

### Deney 5 — Kalibrasyon ve Eşikli Hungarian Atama (`stage3_assigner.py`)
- **Çalışanlar:**
  - Görülmemiş doğrulama sorgularında eğitilen 8 özellikli `CalibratedMetaScorer` ile **ECE = 0.0040–0.0046** (gerçek olasılık kalibrasyonu).
  - Bipartite grafiğin bağlı bileşenlere bölünmesi sayesinde **~5 ms** içinde çalışan kesin Hungarian ataması, çakışmaları çözerek Greedy Top-1 üzerine net **+16 ile +30** ek doğru eşleşme kazandırdı (`D-Ala-D-Ala → alaala`, `NADH → nadh`, `(S)-Hydroxydecanoyl-CoA → 3hdcoa`).
  - Açık-dünya stres testinde `UNMATCHED` eşiği (`tau = 0.35`) ile Recon3D-dışı bileşiklerin **%93–95**'i zorla yanlış bir yere atanmadan reddedildi.

### Deney 6 — 308 KB Offline ChEBI Sinonim Katmanı (Kırılma Noktası)
- **Tespit:** Saf dil modeli yaklaşımı, harf veya yapı benzerliği taşımayan eski/yaygın ad ↔ IUPAC çiftlerinde (`Spinacene ↔ Squalene`, `Brachiose ↔ Isomaltose`, `Grape sugar ↔ D-Glucose`) doğal olarak ~%82 tavanına takıldı.
- **Çözüm:** Test setimiz KEGG tabanlı olduğu için **KEGG'e hiç dokunmadan**, yalnızca Recon3D'nin kendi `chebi` ID'leri üzerinden EBI ChEBI veritabanından **784 metabolit için 10.570 sinonim** içeren **308 KB**'lık offline bir dosya (`data/recon3d_chebi_synonyms.json`) çıkarılıp Stage 1 + Stage 2'ye bağlandı.
- **Sonuç:**
  - Stage 1 Recall@20: **%95.3 → %99.3** (993/1000)
  - Greedy Top-1: **%79.8 → %94.2** (942/1000)
  - Hungarian (`tau=0.01`): **%82.0 → %95.8** (958/1000, Precision **%96.2**)
  - Açık-dünya (`tau=0.35`): **%93.1** Recon3D-içi Recall, **%96.0** Precision, **%93.0** Recon3D-dışı reddi.

---

## 5. Tüm Aşamaların Karşılaştırma Tablosu (`test_1000.csv`) — tarihsel

> ⚠️ Bu tablodaki sayılar ayar seçiminde de kullanılan `test_1000.csv` üzerindedir ve 9–12. satırlar ChEBI sözlüğünün test sorgularını birebir içermesinden dolayı şişmiştir. Aşamalar arası **göreli** karşılaştırma için tutulmuştur; raporlanacak sayılar **Bölüm 5b**'dedir.

| Aşama / Deney | R@1 (Doğruluk) | R@10 / R@20 | MRR / Precision | Not |
|---|---:|---:|---:|---|
| 1. Saf Çoklu k-mer + 1. Önlem | 69.8% | 84.5% (@10) | MRR 0.753 | `NO-DB` R@10 %99.8 |
| 2. + Tür Ödül/Ceza (Orijinal `T2=0.14`) | 71.6% | 83.4% (@10) | MRR 0.763 | R@1 ↑ ama T2 cezası R@10'u düşürdü |
| 3. + Hibrit Ön Filtre (`T2=0.04`, 7+3) | 71.3% | 85.1% (@10) | MRR 0.764 | `NO-DB` R@10 **%100.0** |
| 4. + `SapBERT` Bi-Encoder (`2:1 Interleaved`) | 75.7%* | **95.3%** (@20) | MRR 0.810* | *Skor füzyonu R@1; Interleaved R@20 %95.3 |
| 5. + İlk Cross-Encoder (dengesiz veri) | 71.3% | 95.3% (@20) | MRR 0.778 | Semantik unutma (`NO-DB` %93.5) |
| 6. + Dengeli Cross-Encoder + Stage 1 Füzyon | 78.1% | 95.3% (@20) | MRR 0.832 | `kegg_real_diff` +11.3 puan toparlandı |
| 7. + Listwise CE + BiGG ID + Kalibratör (Greedy) | 79.8% | 95.3% (@20) | ECE 0.0057 | Kısa kısaltma önyargısı kırıldı |
| 8. + Eşikli Hungarian (ChEBI öncesi, `tau=0.01`) | 82.0% | 95.3% (@20) | Prec 82.4% | Çakışma çözümü net +13/+30 doğru |
| 9. + 308 KB Offline ChEBI Sinonim (Greedy) | **94.2%** | **99.3%** (@20) | ECE 0.0046 | KEGG'e dokunmadan +14.4 puan |
| **10. Tam Hat + Eşikli Hungarian (`tau=0.01`)** | **95.8%** | **99.3%** (@20) | **Prec 96.2%** | **958 / 1000 doğru** |
| **11. Tam Hat + Eşikli Hungarian (`tau=0.15`)** | **94.9%** | **99.3%** (@20) | **Prec 96.9%** | 6.2 ms atama süresi |
| **12. Tam Hat + Eşikli Hungarian (`tau=0.35`)** | **93.2%** | **99.3%** (@20) | **Prec 97.4%** | Açık-dünyada %93.0 decoy reddi |

---

## 5b. Düzeltilmiş Değerlendirme Protokolü (`build_eval_splits.py` + `eval_protocol.py`)

### Neler değişti
1. **Dev / Test ayrımı:** `test_1000.csv` kategori oranları korunarak **dev (%30)** ve kilitli **test (%70)** olarak bölündü. `tau` ve yöntem seçimi yalnızca dev'de yapılır (kural: dev `open_dup` senaryosunda F1'i en yüksek `tau`); test bir kez, o ayarla raporlanır. Eğitim sorgularıyla birebir aynı 9 sorgu çıkarıldı.
2. **ChEBI ablasyonu:** `full` (sözlük olduğu gibi — "sorgu sözlükte var" durumu), `holdout` (değerlendirilen sorgularla normalize-edilmiş olarak aynı olan 962 sinonim çıkarıldı — "sorgu sözlükte yok" durumu), `off` (ChEBI yok).
3. **Tekrar sorgular (`dup`):** Metabolitlerin ~%15'i için aynı bileşiğin ikinci bir adı eklendi. Gerçek listelerde aynı bileşik farklı adlarla gelebilir; Hungarian'ın 1'e-1 kısıtının bedeli bu sayede görünür.
4. **Tuzaklar:** Yeni tohumla, dev/test ayrık 200+200 Recon3D-dışı KEGG bileşiği; başka adla Recon3D'de (isim, kural varyantı, ChEBI sinonimi) bulunanlar ve CE eğitiminde görülenler elendi.
5. **Metrikler:** Precision paydasına tuzaklara yapılan atamalar da dahil; kalibrasyon **sorgu başına top-1** üzerinden (çift bazlı ECE, 19 kolay negatif yüzünden yapay olarak küçük çıkar); %95 Wilson aralıkları; `dict-hit` = doğru adayın Stage 1'de birebir (sözlük/kural varyantı) eşleşmeyle bulunma oranı.

### Test sonuçları (N = 694 ana + 104 tekrar + 200 tuzak; dev'de seçilen `tau = 0.40`)

*Aşağıdaki tablolar kod düzeltmelerinden önceki koşudur (`results/eval_protocol_20261221_142212.json`); düzeltme sonrası değişim "Kod hata düzeltmeleri" alt bölümündedir.*

**Eşiksiz sıralama (Recon3D-içi 798 sorgu):**

| ChEBI | Stage 1 R@20 | Top-1 (95% CI) | MRR | `kegg_real_diff` Top-1 | `nodb_perturbed` Top-1 | `dup_kegg` Top-1 | dict-hit |
|---|---:|---:|---:|---:|---:|---:|---:|
| full | 99.1% | **93.2%** [91.3, 94.8] | 0.957 | 91.9% | 96.0% | 79.2% | 71.2% |
| holdout | 97.5% | **82.3%** [79.5, 84.8] | 0.873 | 70.2% | 96.0% | 66.0% | 42.7% |
| off | 95.1% | **77.2%** [74.2, 80.0] | 0.827 | 60.4% | 95.3% | 60.4% | 35.6% |

**Atama (en gerçekçi senaryo `open_dup`: ana + tekrar + tuzak):**

| ChEBI | Yöntem | Precision | Recall | F1 | Tuzak reddi | Tekrar-sorgu recall |
|---|---|---:|---:|---:|---:|---:|
| full | Greedy + eşik | 92.8% | **91.6%** | **92.2%** | 89.0% | 86.5% |
| full | Hungarian | 93.9% | 80.8% | 86.9% | 95.0% | 42.3% |
| holdout | Greedy + eşik | 88.9% | **77.3%** | **82.7%** | 89.5% | 74.0% |
| holdout | Hungarian | 90.7% | 69.3% | 78.6% | 94.0% | 36.5% |
| off | Greedy + eşik | 87.1% | **69.9%** | **77.6%** | 87.5% | 70.2% |
| off | Hungarian | 87.9% | 61.9% | 72.6% | 89.5% | 29.8% |

Tekrar sorgu olmayan senaryolarda (`closed`, `open`) Hungarian, greedy'den biraz daha yüksek precision ve tuzak reddi verir; tam tablo `results/eval_protocol_*.json` içindedir.

### Bulgular
- **Genelleme gücü ≈ %77–82 Top-1**, %94–96 değil. `kegg_real_diff`'te ChEBI'nin katkısının büyük kısmı (60.4 → 91.9) sorgunun sözlükte birebir bulunmasından geliyor; sözlükte olmayan adlarda katkı +10 puan (60.4 → 70.2). Gerçek kullanımda ikisinin arasında bir yerde olunur ve bu oran kullanıcının ad kaynağına bağlıdır. Not: `holdout` sadece birebir (normalize) eşleşmeleri çıkarır; `-ic acid ↔ -ate` gibi kural varyantıyla eşleşen sinonimler kalır, bu yüzden 70.2% hâlâ hafif iyimserdir.
- **Hungarian, aynı bileşik iki farklı adla geldiğinde zarar veriyor:** tekrar sorguların yalnızca %30–42'si doğru atanıyor (greedy'de %70–87) ve F1 her modda greedy'nin 4–6 puan altında. Varsayılan yöntem greedy + eşik olmalı; Hungarian yalnızca girdinin tekil metabolitlerden oluştuğu biliniyorsa kullanılmalı.
- **Kalibrasyon önceki rapordaki kadar iyi değil:** top-1 ECE 0.07–0.09 (çift bazlı ECE 0.005–0.008 görünüyordu). Kalibratör ağırlıklı olarak sentetik bozulmalardan oluşan Recon3D val sorgularında eğitiliyor; KEGG tipi sinonimlerde fazla güvenli.
- **`nodb_perturbed` (%95–96)** CE eğitim artırmasıyla aynı bozulma üretecinden geldiği için sentetik gürültüye uyumu ölçer; gerçek dünya yazım çeşitliliğinin kanıtı değildir.

### Kod hata düzeltmeleri (2026-12-21)

| Dosya | Hata | Düzeltme |
|---|---|---|
| `recon_loader.py` | Sondaki "formül" regex'i her element-benzeri dizgeyi siliyordu: `Uroporphyrinogen III → Uroporphyrinogen`, `2',3'-Cyclic UMP → 2',3'-Cyclic`, `Clupanodonyl CoA → Clupanodonyl` (13 isim). Deney 4'teki "`2',3'-Cyclic UMP` `DCDP`'ye yeniliyordu" vakasının asıl nedeni büyük olasılıkla budur. | Yalnızca kaydın kendi formülü ya da `C..H..` ile başlayan organik formül kırpılıyor; doğru kırpılan 144 isim aynı kaldı. |
| `chem_normalizer.py` | `16:0` korunması hiç çalışmıyordu (`COLON` yer tutucusu silinip gidiyordu): sorgu `c16 0 coa`, indeks varyantı `c16:0 coa` oluyordu. | Yalnızca iki rakam arasındaki `:` korunuyor; `C16:0-CoA` artık Palmitoyl-CoA'ya birebir eşleşiyor. |
| `chem_normalizer.py` | `hexadecanoate → palmitoate`, `hexadecanoic acid → palmitoic acid` (yanlış triviyal ad). | `-oate/-oic` bağlantı `o`'su tüketiliyor: `palmitate`, `palmitic acid`. |
| `chem_normalizer.py` / `recon_loader.py` | Opak ID listesi iki yerde farklıydı; `CE4790`, `M01389` gibi ID'ler indekse varyant olarak giriyordu. | Tek tanım: `chem_normalizer.OPAQUE_ID_RE`. |
| `dense_retriever.py` | Önbellek yalnızca satır sayısıyla doğrulanıyordu; isim temizleme değişince bayat vektörler sessizce kullanılıyordu. | Önbellekte model + metin parmak izi (`fingerprint`) tutuluyor; uyuşmazsa yeniden hesaplanıyor. |
| `prepare_listwise_data.py` | KEGG semantik gruplarında pozitiflerin yalnızca 10'unda, negatiflerin 8.033'ünde `(bigg_id)` eki vardı → "ekli aday negatiftir" kısayolu. | Bu gruplarda Recon3D tuzakları eksiz ekleniyor (ekli negatif 8.033 → 392, kalanlar isimlerin kendi parantezleri). **Etkisi için CE'nin yeniden eğitilmesi gerekir; mevcut `models/ce_listwise` değişmedi.** |

**Etki (aynı CE modeli, aynı kilitli test; `results/eval_protocol_20261221_143129.json`):**

| ChEBI | Top-1 önce → sonra | `kegg_real_diff` Top-1 | Greedy `open_dup` F1 |
|---|---:|---:|---:|
| full | 93.2% → 93.2% | 91.9% → 91.9% | 92.2% → 92.0% |
| holdout | 82.3% → 82.7% | 70.2% → 71.0% | 82.7% → 83.2% |
| off | 77.2% → 77.6% | 60.4% → 61.2% | 77.6% → 77.6% |

Değişimler güven aralıklarının içinde: test setinde düzeltilen isimlerden yalnızca 3'ü, `x:y` lipit gösterimli 21 sorgu ve 4 IUPAC yağ asidi sorgusu var. Düzeltmeler doğruluk açısından gerekli, ancak bu test seti onların etkisini ölçmek için küçük. Ayrıca CE, eski (hatalı) aday metinleriyle eğitildiği için tam etki yeniden eğitimden sonra görülecek.

### Düzeltilmiş veriyle yeniden eğitim (`models/ce_listwise_v2`)

Düzeltilmiş isim temizleme, ID kısayolu giderilmiş listwise gruplar ve `eval_queries.csv` sorgularının (tuzaklar dahil) eğitimden dışlanmasıyla aynı ayarlarda (3 epoch, lr 2e-5, BCE 0.35, ChEBI'siz negatif madenciliği) yeniden eğitildi. Eski model ve veri dosyaları korunmuştur. Her model kendi val çiftleriyle kalibre edildi (`ce_val.jsonl` / `ce_val_v2.jsonl`).

| ChEBI | Top-1 v1 → v2 | `kegg_real_diff` Top-1 | `nodb_perturbed` Top-1 | Greedy `open_dup` P / R / F1 (v1 → v2) | Tuzak reddi |
|---|---:|---:|---:|---|---:|
| full | 93.2 → 93.9 | 91.9 → 93.2 | 96.0 → 95.3 | 92.7/91.4/92.0 → 93.8/91.1/92.4 | 89.0 → 92.5 |
| holdout | 82.7 → 83.1 | 71.0 → 72.9 | 96.4 → 95.3 | 89.2/77.9/83.2 → 89.7/76.4/82.5 | 89.5 → 91.0 |
| off | 77.6 → 77.9 | 61.2 → 62.9 | 95.3 → 94.9 | 87.2/69.9/77.6 → 87.3/68.3/76.7 | 88.0 → 87.5 |

(v1 = mevcut `ce_listwise`, kod düzeltmeleri sonrası koşu `results/eval_protocol_20261221_143129.json`; v2 = `results/eval_protocol_20261221_145937.json`.)

**Sonuç:** Fark tüm metriklerde güven aralıklarının içinde (tek tohum, 798 sorgu). Sıralamada `kegg_real_diff` +1.3–1.9 puan ve tuzak reddinde küçük bir artış var, eşikli recall'da küçük bir düşüş var; anlamlı bir iyileşme ya da kötüleşme yok. v2, doğru aday metinleriyle ve kısayolsuz eğitildiği için tutarlılık açısından tercih edilebilir, ancak performans iddiası için tohum tekrarları ve eşleştirilmiş bir test (sorgu bazlı McNemar) gerekir. Darboğaz CE değil: sözlükte olmayan semantik sinonimler (`kegg_real_diff` holdout ~%71–73) ve kalibrasyon (top-1 ECE ~0.07–0.09).

```bash
.venv/bin/python scripts/data/fetch_kegg_compounds.py   # data/kegg_compounds.tsv (repoda yok; KEGG akademik kullanım koşulları)
.venv/bin/python scripts/train/prepare_ce_data.py --train-out data/ce_train_v2.jsonl --val-out data/ce_val_v2.jsonl
.venv/bin/python scripts/train/prepare_listwise_data.py --in-train data/ce_train_v2.jsonl --in-val data/ce_val_v2.jsonl \
    --out-train data/ce_listwise_train_v2.jsonl --out-val data/ce_listwise_val_v2.jsonl
.venv/bin/python scripts/train/train_ce_listwise.py --train-file data/ce_listwise_train_v2.jsonl \
    --val-file data/ce_listwise_val_v2.jsonl --out-dir models/ce_listwise_v2
.venv/bin/python scripts/eval/eval_protocol.py --model-dir models/ce_listwise_v2 --val-file data/ce_val_v2.jsonl
```

### Kalibrasyon düzeltmesi (`ListwiseNullCalibrator`)

**Sorun:** Eski kalibratör (8 özellikli nokta-bazlı LR) yalnızca Recon3D val sorgularında eğitiliyordu; bu sorguların hepsinin gerçek bir karşılığı var ve çoğu sentetik bozulma. Model "hiçbir aday doğru değil" durumunu (Recon3D-dışı bileşik, Stage 1 kaçırması) ve KEGG tipi sinonimleri hiç görmüyordu → top-1 ECE 0.07–0.09.

**Çözüm:**
- `stage3_assigner.ListwiseNullCalibrator`: her sorgu için tek softmax `[yok, aday_1 … aday_20]`. Aday puanı = `w·x_j` (aynı 8 özellik); "yok" puanı = `v·q + b`, `q` sorgu düzeyi özellikler (en yüksek CE logiti, 1.–2. aday farkı, en yüksek dense/sparse skoru, birebir eşleşme var mı). Hedef, doğru aday listede yoksa "yok" sınıfıdır.
- Kalibratörler **dev**'de (ana + tekrar + tuzak) eğitilir; dev metrikleri metabolit bazlı 5 katlı çapraz uydurmayla (out-of-fold) hesaplanır, test için tüm dev'de eğitilen kalibratör kullanılır. Kalibratör seçimi dev'de en düşük top-1 Brier ile yapılır: **üç ChEBI modunda da `dev_listwise_null` seçildi.**

**Test sonuçları (`models/ce_listwise_v2`, `results/eval_protocol_20261221_150824.json`):**

| ChEBI | Kalibratör | Top-1 | Top-1 ECE | Top-1 Brier | Greedy `open_dup` P / R / F1 | Tuzak reddi | Tekrar-sorgu recall |
|---|---|---:|---:|---:|---|---:|---:|
| full | eski (val, nokta) | 93.9% | 0.074 | 0.072 | 93.8 / 91.1 / 92.4 | 92.5% | 87.5% |
| full | dev, nokta | 95.1% | 0.093 | 0.071 | 95.3 / 93.6 / 94.4 | 95.0% | 90.4% |
| full | **dev, listwise + yok** | **96.5%** | **0.026** | **0.035** | **97.2 / 94.0 / 95.5** | **97.0%** | 91.3% |
| holdout | eski (val, nokta) | 83.1% | 0.087 | 0.113 | 89.7 / 76.4 / 82.5 | 91.0% | 74.0% |
| holdout | dev, nokta | 84.6% | 0.089 | 0.106 | 86.7 / 81.8 / 84.2 | 90.0% | 77.9% |
| holdout | **dev, listwise + yok** | **86.0%** | **0.040** | **0.072** | 89.0 / **83.5** / **86.2** | 90.5% | 80.8% |
| off | eski (val, nokta) | 77.9% | 0.082 | 0.127 | 87.3 / 68.3 / 76.7 | 87.5% | 69.2% |
| off | dev, nokta | 78.4% | 0.081 | 0.108 | 87.6 / 71.9 / 79.0 | 95.0% | 73.1% |
| off | **dev, listwise + yok** | **79.1%** | **0.043** | **0.089** | 87.0 / **74.4** / **80.2** | 94.0% | 75.0% |

**Bulgular:**
- Top-1 ECE yarıya iniyor (0.074–0.087 → 0.026–0.043), Brier %30–50 düşüyor. Asıl kazanç "yok" seçeneğinden geliyor: aynı nokta-bazlı LR'yi dev'de eğitmek ECE'yi düzeltmiyor (0.081–0.093).
- Daha iyi olasılıklar daha iyi eşik demek: greedy `open_dup` F1 +3.1 / +3.7 / +3.5 puan, recall +3–6 puan; precision korunuyor ya da artıyor.
- Top-1 de +1.2–2.9 puan artıyor, çünkü kalibratör adayları yeniden sıralıyor (CE, dense ve sparse sinyallerini dev'de öğrenilmiş ağırlıklarla birleştiriyor).
- Hungarian hâlâ tekrar sorgularda zayıf (tekrar recall %35–40); varsayılan yöntem greedy + eşik olarak kalmalı.

**Üretim kalibratörü (`fit_calibrator.py` → `models/calibrator_ce_listwise_v2.json`):** dev sorguları hem `full` hem `holdout` ChEBI rejiminde birlikte kullanılarak eğitildi (üretimde adların bir kısmı sözlükte olacak, bir kısmı olmayacak); `tau` out-of-fold dev'de iki rejimin ortalama F1'i ile seçildi (greedy ve Hungarian için 0.25). Kilitli test, gerçek çıkarım yolu (`reconcile.Reconciler`) üzerinden: ChEBI açık greedy Top-1 %96.5, top-1 ECE 0.035, P/R/F1 95.5/95.7/95.6, tekrar-sorgu recall %92.3; ChEBI kapalı greedy Top-1 %77.2, ECE 0.039, F1 79.7. Bu sayılar `eval_protocol.py` sonuçlarıyla tutarlı, yani çıkarım yolu değerlendirmedeki özellikleri birebir üretiyor.

**Dikkat:** Dev, testle aynı kaynaktan (aynı KEGG ad dağılımı, aynı tuzak üreteci, aynı bozulma üreteci) geliyor. Kalibratör artık bu dağılıma uydurulduğu için kazancın bir kısmı benchmark'a özgü olabilir. Gerçek kullanıcı listelerinde (farklı ad kaynakları, ilaçlar/ksenobiyotikler gibi daha zor tuzaklar) kalibrasyon yeniden kontrol edilmeli; ideal olan, gerçek bir çalışma listesinden küçük, etiketli bir kalibrasyon seti.

### Komutlar
```bash
.venv/bin/python scripts/data/build_eval_splits.py          # data/eval_queries.csv (bir kez)
.venv/bin/python scripts/eval/eval_protocol.py              # full / holdout / off -> results/eval_protocol_<zaman>.json
.venv/bin/python scripts/eval/eval_protocol.py --chebi holdout
```

---

## 5c. Gerçek Dünya Testi (MetaboLights, `build_real_testset.py` + `eval_real.py`)

Sentetik benchmark'ın (KEGG adları + üretilmiş yazım hataları) gerçek kullanımı ne kadar yansıttığını görmek için **80 halka açık insan MetaboLights çalışmasından**, gönderenlerin kendi yazdığı metabolit adları toplandı (62.557 satır). Doğru cevap, gönderenin verdiği ChEBI/HMDB ID'sinin Recon3D'nin kendi `chebi`/`hmdb` bağlantılarına eşlenmesiyle **otomatik** çıkarıldı; hiçbir şey bu sette eğitilmedi veya ayarlanmadı.

- **1.227 benzersiz ad** Recon3D'de etiketli (`in_recon`); 10.081 adın ID'si hiçbir Recon3D metabolitinde yok (`id_not_in_recon`, değerlendirmede rastgele 1.000'i kullanıldı).
- In-Recon adların **%70'i ChEBI sinonim tablomuzda birebir geçiyor** (MetaboLights adları sıklıkla ChEBI'den doldurulur). Bu yüzden `chebi_on` iyimser üst sınır, `chebi_holdout` (test adlarına eşit ChEBI sinonimleri çıkarılmış) "ad sözlükte yok" durumu.
- Set gerçekçi zorluklar içeriyor: GC-MS türevlenmiş adlar (`Glycine, 3TMS`, `Butanedioic acid, oxo(trimethylsilyl)-, bis...`), m/z–RT ekleri (`L-Glutamine _mz147.07608@RT1.688min`), büyük harf, kısaltma, stereo belirtilmemiş adlar.

| Rejim | Top-1 (95% CI) | Çalışma sayısıyla ağırlıklı Top-1 | Stage 1 R@20 | Greedy τ=0.25 Precision | Recall | Top-1 ECE (ort. P) |
|---|---|---|---|---|---|---|
| ChEBI açık (üretim) | **92.5%** [90.9, 93.8] | 94.6% | 98.6% | **95.6%** | 86.4% | 0.070 (0.856) |
| ChEBI holdout | **86.4%** [84.4, 88.2] | 89.4% | 97.7% | 91.0% | 79.5% | 0.092 (0.785) |
| ChEBI kapalı | 77.7% [75.3, 79.9] | 84.5% | 95.0% | 87.5% | 69.7% | 0.088 (0.723) |

**Hata analizi (ChEBI açık, 167 hata; holdout 251):**

| Neden | Açık | Holdout | Not |
|---|---|---|---|
| GC-MS türev adları (TMS/MEOX) | 69 | 69 | Çoğu top-1'de doğru ama olasılık eşiğin altında; kural tabanlı türev soyma ile düzeltilebilir |
| m/z–RT ekleri | 13 | 13 | `_mz…@RT…` eklerinin soyulması yeterli |
| Recon3D içi kopya metabolitler / etiket belirsizliği | 37 | 50 | Örn. `hmcarn` vs `HC00576` (ikisi de homocarnosine), `3hivac` vs `CE2028`; tahmin çoğunlukla aslında doğru |
| Diğer (gerçek hatalar) | 48 | 119 | Stereo belirtilmemiş amino asitlerde D-formu seçme (`serine` → ser__D), dipeptitler (`Leu-Leu` → leu__L), nükleotid fosfat sayısı (`cGMP` → GMP, `UDP` → UDPglucose), yaygın adlar (`Ketoleucine`, `2,6-Dihydroxypurine`) |

**Recon3D dışı adlar:** 1.000 `id_not_in_recon` adın 168'i eşlendi. 40'lık örnekte yaklaşık yarısı aslında doğru eşleşmeydi: Recon3D'de bileşik var ama ID bağlantısı eksik (`Valeric acid`, `p-Cresol`, `SM(d18:1/21:0)`, `Decanoylcarnitine`). Kalanı gerçek yanlış pozitif (`4-acetamidobenzoic acid` → 4-acetamidobutanoate, `D-Glutamic acid` → L-Glutamate). Gerçek yanlış pozitif oranı kabaca %8–10.

**Sonuçlar:**
- Gerçek dünyada başarı sentetik benchmark ile uyumlu: üretim ayarında Top-1 %92.5, eşleştirilenlerin %95.6'sı doğru. Sözlükte olmayan adlarda Top-1 %86.4.
- Kalibratör gerçek veride **fazla temkinli** (ortalama olasılık doğruluktan 7 puan düşük), bu yüzden doğru top-1'lerin bir kısmı `UNMATCHED` kalıyor (recall %86.4). Gerçek setin bir kısmıyla yeniden kalibrasyon bunu düzeltir; bunun için set dev/test olarak bölünmeli.
- En ucuz kazançlar model değil ön işleme: GC-MS türev adlarını ve m/z–RT eklerini soymak ~80 hatayı hedefliyor; stereo belirtilmemiş amino asit/şekerde biyolojik formu (L-amino asit, D-şeker) tercih etmek de bir kısmını.
- Sınırlama: etiketler yalnızca ID'si olan Recon3D metabolitlerini kapsar; Recon3D'nin hiç dış bağlantısı olmayan 1.116 metaboliti bu sette hedef olarak yer alamaz.

### 5d. Sorgu kuralları (`query_rules.py`, `reconcile.py` içinde varsayılan açık)

5c'deki hata analizine göre eklenen, model veya kalibratör değiştirmeyen ön/son işleme:
- **Ad temizleme (`clean_query`):** m/z–RT ekleri (`L-Glutamine _mz147.07608@RT1.688min` → `L-Glutamine`); GC-MS türevleri (`Glycine, 3TMS` → `Glycine`, `Fructose, 5TMS, 1MEOX` → `Fructose`, `Butanoic acid, 4-[bis(trimethylsilyl)amino]-, trimethylsilyl ester` → `4-aminobutanoic acid`, `Propanoic acid, 2,3-bis[(trimethylsilyl)oxy]-…` → `2,3-dihydroxypropanoic acid`); 3 harfli peptit kodları (`Leu-Leu` → `Leucylleucine`).
- **Stereo varsayılanı (`apply_stereo_default`):** Ad D/L belirtmiyorsa ve bir metabolitin hem `__L` hem `__D` formu aday listesindeyse, iki formun olasılığı biyolojik varsayılan forma verilir (şeker ve şeker alkol/asitlerinde D, diğerlerinde L). `serine` artık ser__D değil ser__L; `D-…`, `L-…`, `(S)-…` yazılmış adlara dokunulmaz, `DL-` belirtilmemiş sayılır.
- Kapatmak için: `reconcile.py --no-query-rules` / `Reconciler(query_rules=False)` / `eval_real.py --no-query-rules`.

| Rejim (gerçek set, N=1.227) | Top-1 | Precision | Recall (doğru eşlenen) | Top-1 ECE |
|---|---|---|---|---|
| ChEBI açık — kurallar yok → **var** | 92.5 → **94.2%** | 95.6 → **96.5%** | 86.4 → **93.3%** | 0.070 → **0.023** |
| ChEBI holdout — yok → **var** | 86.4 → **88.5%** | 91.0 → **92.5%** | 79.5 → **86.7%** | 0.092 → **0.047** |
| ChEBI kapalı — yok → **var** | 77.7 → **79.2%** | 87.5 → **88.9%** | 69.7 → **76.2%** | 0.088 → **0.035** |

- Hata sayısı (ChEBI açık) 167 → 82; kalan GC-MS/m/z hatası 82 → 6. Kazancın çoğu recall'da: türev adlarında doğru aday zaten bulunuyordu, ad temizlenince model emin oluyor ve "kalibratör fazla temkinli" görüntüsü de büyük ölçüde kayboluyor (ECE 0.070 → 0.023).
- Recon3D dışı adlarda eşleşen sayısı 168 → 178 (1.000'de); yaklaşık yarısının etiket eksikliği olduğu 5c'de görülmüştü.
- **Sentetik kilitli test (gerileme kontrolü, `fit_calibrator.py --test-check-only`):** ad temizleme bu setteki 1.540 sorgunun hiçbirini değiştirmiyor; stereo kuralıyla ChEBI açık greedy Top-1 96.5 → 96.7%, F1 95.6 → 95.9; ChEBI kapalı Top-1 77.2 → 77.6%, F1 79.7 → 80.1. Gerileme yok.
- **Dikkat:** Kurallar bu gerçek setin hatalarına bakılarak yazıldı; buradaki artış iyimserdir. Kurallar genel GC-MS/raporlama kalıplarını hedeflese de bağımsız doğrulama için başka çalışmalardan yeni bir gerçek set gerekir (`build_real_testset.py` farklı `SEED` ile, zaten taranmış çalışmalar hariç tutularak).
- Kalan başlıca hatalar: Recon3D içi kopyalar/etiket belirsizliği (`hmcarn` vs `HC00576`, `Xylulose` → D/L), dipeptit dışı yaygın adlar (`Ketoleucine`, `2,6-Dihydroxypurine`, `Hippurate`), nükleotid karışıklıkları (`cGMP` → GMP, `UDP` → UDPglucose).

### 5e. Bağımsız doğrulama (`data/real_holdout.csv`)

5d'deki kurallar 5c setinin hatalarına bakılarak yazıldığı için, **hiç kullanılmamış 80 yeni insan çalışmasından** (5c ile ortak çalışma yok, farklı tohum) ikinci bir set kuruldu ve 5c'de geçen tüm adlar (normalize edilmiş) çıkarıldı. Bu sete bakılarak hiçbir kural veya parametre değiştirilmedi.

- 1.164 in-Recon ad; ancak **730'u tek bileşik adı değil, aday listesi** (`Thalidomide;Thymidine;Telbivudine`, `Uracil|4-Carboxypyrazole`). Bunlar neredeyse tamamen iki çalışmadan (MTBLS12654, MTBLS16606) geliyor. 5c'de bu biçimden yalnızca 2 ad vardı. Değerlendirme artık bunları `multi_candidate` olarak ayrı raporluyor.
- Karşılaştırılabilir alt küme: **434 tek ad**.
- **Seçim yanlılığı:** 5c'de geçen her ad çıkarıldığı için `valine`, `citrate` gibi en yaygın adlar bu sette yok. Bu set yapısı gereği daha nadir ve daha zor adlardan oluşuyor.

| Tek adlar (N=434) | Top-1 | Precision | Recall | Kurallar kapalı → açık (Top-1 / Recall) |
|---|---|---|---|---|
| ChEBI açık | **87.6%** | 92.6% | 83.9% | 87.3 → 87.6 / 83.4 → 83.9 |
| ChEBI holdout | **81.3%** | 89.5% | 76.7% | 81.1 → 81.3 / 76.3 → 76.7 |
| ChEBI kapalı | 70.5% | 85.3% | 62.7% | 70.3 → 70.5 / 61.5 → 62.7 |

Aday listeleri (N=730, ChEBI açık): Top-1 %55.2, ama sistem çoğunu doğru şekilde eşleştirmeden bırakıyor (recall %6.4, precision %79.7).

**Bulgular:**
- **Kurallar zarar vermiyor ama bu sette kazançları küçük** (+0.2–1.2 puan). Bu sette GC-MS türev adı neredeyse yok (in-Recon adların yalnızca 13'ü temizleniyor). Yani GC-MS kurallarının kazancı bağımsız olarak doğrulanamadı; doğrulanan, kuralların türev içermeyen listelere zarar vermediği. Recon3D dışı adlarda eşleşen sayısı 121 → 127 (1.000'de).
- **Tek adlarda başarı 5c'den düşük:** Top-1 %87.6 (5c: %94.2), sözlük dışı %81.3 (5c: %88.5). Bunun bir kısmı seçim yanlılığından (yaygın adlar çıkarıldı), bir kısmı etiket gürültüsünden geliyor. 30 hatalık örnekte yaklaşık 7'sinde gönderenin verdiği ID adla uyuşmuyordu (`TAURODEHYDROCHOLATE` → N-Acetylneuraminate, `His-Lys` → Guanosine, `Dipivefrin` → Biliverdin).
- **Gerçek zayıflıklar:**
  - Nükleotitlerde deoksi karışıklığı: `Guanosine diphosphate` → dGDP, `Guanosine-5'-triphosphate` → dGTP.
  - Kısaltmalar: `DCA` → Decanoate, `TDCA` → Tetradecanoate.
  - Konum izomerleri: `.beta.-glycerophosphate` → glycerol 3-phosphate.
  - `Alpha-Aminobutyric Acid` → 4-aminobutanoate.
- **Gerçekçi beklenti:** Tipik bir liste yaygın ve nadir adları karıştırır, bu yüzden tek adlarda Top-1 kabaca **%87–94**. Ad sözlükte değilse **%81–88**.

### 5f. Nükleotid adları (`nomenclature.py`, `eval_nucleotides.py`)

**Sorun:** Recon3D 32 nükleotidi yalnızca kısaltmayla adlandırıyor (`ATP`, `GDP`, `DGDP`, `CAMP`, `DTMP`). "Guanosine diphosphate" ile `GDP` arasındaki tek bağ ChEBI sinonimleriydi; sinonim yoksa sistem deoksi forma, nükleozide veya pirofosfata kayıyordu. Buna iki işaretçi hatası ekleniyordu: `DGDP` gibi kısaltmalar "deoxy" olarak, `Thymidylic acid` gibi adlar monofosfat olarak algılanmıyordu.

**Düzeltme:**
- `nomenclature.py`: Bu 32 kısaltmadan standart adlandırmayla tam adlar üretiliyor (`guanosine 5'-diphosphate`, `2'-deoxyguanosine diphosphate`, `deoxy-GTP`, `adenylic acid`, `adenosine 3',5'-cyclic phosphate`). Stage 1 varyant tablosuna her ChEBI rejiminde ekleniyor. Test verisinden değil, kısaltmanın kendisinden türetiliyor.
- `chem_markers.py`: "deoxy" işaretçisi `dGDP`, `DATP` gibi kısaltmaları da tanıyor; timidin nükleotitleri hariç, çünkü Recon3D onları yalnızca `DTMP` olarak adlandırıyor. Monofosfat işaretçisi `-ylic acid` / `-ylate` adlarını da tanıyor.

**Hedefli test (`eval_nucleotides.py`):** Bu 32 metabolitin ChEBI küratörlerince yazılmış 416 belirsiz olmayan sinonimi, ChEBI katmanı kapalı. Top-1 **%27.2 → %85.6**, doğru eşleşme %12.0 → %71.9. Kalan hatalar çoğunlukla ticari adlar (`Myotriphos`, `Glucobasin`) ve uzun IUPAC biçimleri. Not: `deoxy-GTP` ve `2'-deoxy-5'-guanylic acid` biçimleri bu testin hatalarına bakıldıktan sonra eklendi; ikisinin katkısı +1.9 puan.

| Set (Top-1 / Recall) | Önce (5d kurallarıyla) | Sonra |
|---|---|---|
| Gerçek set 1, ChEBI açık | 94.2 / 93.3 | **94.3 / 93.4** |
| Gerçek set 1, ChEBI holdout | 88.5 / 86.7 | **89.3 / 87.5** |
| Gerçek set 1, ChEBI kapalı | 79.2 / 76.2 | **82.2 / 80.0** |
| Bağımsız set tek adlar, ChEBI açık | 87.6 / 83.9 | **87.8 / 84.1** |
| Bağımsız set tek adlar, ChEBI holdout | 81.3 / 76.7 | **82.5 / 77.6** |
| Bağımsız set tek adlar, ChEBI kapalı | 70.5 / 62.7 | **72.6 / 66.1** |
| Sentetik kilitli test, ChEBI açık (greedy F1) | 96.7 / F1 95.9 | 96.5 / F1 95.6 |
| Sentetik kilitli test, ChEBI kapalı (greedy F1) | 77.6 / F1 80.1 | **79.3 / F1 81.6** |

- Kazanç beklendiği gibi en çok sözlüğün eksik olduğu durumda: ChEBI kapalıyken +2–3 puan. ChEBI açıkken nükleotid sinonimleri zaten sözlükte olduğu için etki küçük.
- Sentetik testte ChEBI açıkken 2 sorgu kaybediliyor: `(R)-Lactaldehyde` → lald__L (0.68'e 0.32) ve `(2E)-Octadecenoyl-CoA`. İkisi de nükleotid değil ve zaten sınırdaydı. Yeni varyantlar k-mer indeksinin IDF ağırlıklarını genel olarak biraz kaydırdığı için el değiştirdiler. Sonuç her koşuda aynı (GPU belirsizliği değil).

### 5g. Otomatik / inceleme / eşleşmedi eşikleri (`score_real.py`, `threshold_curve.py`)

Amaç: yanlış atama yerine emin olunmayan adları küratör incelemesine (`REVIEW`) göndermek. `score_real.py` iki gerçek setin her tek adını bir kez puanlayıp `data/real/scored_*.csv`'ye yazar; `threshold_curve.py` eşiği **set 1'de seçer, bağımsız sette doğrular**. `UNMATCHED` eşiği mevcut τ = 0.25.

> Bu bölüm ad kontrolünden (5i) önceki kuralı ölçer (`--no-name-check`). `reconcile.py` artık 5i'deki kuralı kullanır. 5g–5k bölümlerindeki `AUTO` / `REVIEW` sayıları `--review` moduna aittir.

**Eşik kuralı (`review_policy.py`):** `AUTO` = top-1 P ≥ 0.60 ve ilk 3'te aynı ağır-atom formüllü (H hariç: kopyalar, D/L çiftleri, konum izomerleri) başka aday P ≥ 0.03 değil.

| Set / ChEBI | AUTO | AUTO içinde doğru (ölçülen) | REVIEW | REVIEW'da doğru cevap ilk 3'te | UNMATCHED | Recon3D dışı adlardan AUTO |
|---|---|---|---|---|---|---|
| Set 1 / açık | 89.8% | 99.0% | 7.0% | 97.7% | 3.2% | 9.2% |
| Set 1 / sözlük dışı | 81.4% | 97.5% | 12.4% | 94.1% | 6.2% | 9.2% |
| Bağımsız / açık | 79.5% | 96.5% | 11.3% | 89.8% | 9.2% | 7.1% |
| Bağımsız / sözlük dışı | 68.4% | 94.3% | 17.7% | 93.5% | 13.8% | 6.9% |

- **Uçurum:** Ölçülen %99'u her sette garanti etmek için eşik 0.998'e çıkıyor ve AUTO %19–42'ye düşüyor. Sebep, olasılığı 0.9 üstü olan ~%1.5'lik bir "yanlış" çekirdeği.
- **Bu çekirdeğin elle incelemesi** (eşik 0.70, ChEBI açık; set 1'de 17, bağımsız sette 13 hata):
  - Etiket hatası, sistem doğru: 5 + 5. Örnek: `CREATININE` için gönderen Creatine ID'si vermiş, `L(-)-Glutathione` için oksitlenmiş glutatyon.
  - Recon3D kopyası, eşdeğer cevap: 6 + 2. Örnek: `hxa` / `caproic`, `ttdcrn` / `M02973`. Kopyaların bir tarafında dış kimlik olmadığı için kimlikle değil, formülle bulunuyorlar.
  - Adın kendisi belirsiz: 3 + 0 (`Arabitol`, `Xylulose`, `Phosphoglyceric acid`).
  - Gerçek hata: 3 + 6. Örnek: `NIACIN` → Nicotinamide, `Alpha-Aminobutyric Acid` → 4-aminobutanoate, `PAPS` → APS.
  - Düzeltilmiş tahmin: AUTO doğruluğu set 1'de ~%99.5, bağımsız sette ~%98.3. Ölçülen değerler alt sınır.
- **Recon3D dışı adlar:** Bu adların %7–9'u AUTO'ya düşüyor. Daha önceki örneklemeye göre yaklaşık yarısı aslında Recon3D'de var (ID bağlantısı eksik). İlaç ve ksenobiyotik ağırlıklı listelerde gerçek yanlış AUTO oranı daha yüksek olabilir.

### 5h. Aday listesi hücreleri (`eval_candidate_lists.py`)

Hedefsiz MS anotasyonlarında bir sinyal için birden fazla aday aynı hücreye yazılabiliyor: `Thalidomide;Thymidine;Telbivudine`. Bağımsız sette in-Recon adların 730'u böyleydi. Artık bu hücreler parça parça eşleniyor (`query_rules.split_candidate_list`, `Reconciler._list_result`).

Etiket: Araştırmacının hücre için verdiği ID'lerin Recon3D karşılıkları; bunlardan herhangi biri tutarlı bir cevap sayılıyor.

| Ölçüt (in-Recon liste hücreleri, N=732) | Önce (hücre tek ad gibi) | Sonra (parça parça) |
|---|---|---|
| Bir öneri yapılan hücre | 8.3% | **100%** (hepsi `REVIEW`) |
| Önerinin etiketle tutarlı olması | 82.0% | **85.7%** |
| Etiketteki metabolitlerden biri listelenen Recon3D adayları arasında | – | **97.4%** |
| Hücre başına listelenen Recon3D adayı | – | 3.0 |

- **Recon3D dışı liste hücreleri** (300 örnek): Önce %1.7, sonra %31.7'sine öneri yapılıyor; hepsi `REVIEW` ve hücre başına ortalama 0.5 aday. Bunların bir kısmı tek ad setinde gördüğümüz gibi etiket eksikliği olabilir; ölçülmedi.
- **Tek adlar değişmedi:** Set 1'in 2.225 adı yeni `match()`'ten geçirildi. Önerilen eşleşmelerin hiçbiri farklı değil, olasılık farkı en fazla 5·10⁻⁶ (yuvarlama).
- **Bilinen parça düzeyi hatalar** küratörün önüne geliyor: `3'-AMP` → AMP, `5,6-Dihydroxyindole` → 5,6-dihydroxyindole-2-carboxylate. Parça eşleşmeleri tek ad eşleşmeleriyle aynı doğruluktadır.
- **Hız:** Hücre başına ortalama ~9 parça olduğu için uzun listeler tek adlara göre yaklaşık o kadar yavaş eşlenir.

### 5i. Ad kontrolü: AUTO'yu %100'e yaklaştırmak (`name_evidence.py`, `eval_auto_accuracy.py`)

**Sorun:** Model benzer adları sıralıyor, bu yüzden *benzer ama farklı* bir bileşikte de çok emin olabiliyor: `Lys-Glu → Lys-Glu-Glu (0.99)`, `Leu-Leu-Leu → Leu-Leu (0.99)`, `2-Mercaptoethanol → cysteamine (0.88)`. Eşiği yükseltmek bunları ayırmıyor (5g). Ayrıca 5g'deki doğruluk yalnızca Recon3D'de olan adları sayıyordu; Recon3D'de olmayan adların %7–9'u da `AUTO` alıyordu.

**Çözüm:** Modelin olasılığı artık tek başına yetmiyor. `AUTO` için yazılan adın, önerilen metabolitin bilinen bir adı olması gerekiyor. Kontrol iki sözlüğe bakar: Recon3D adları (bağlı ChEBI adlarıyla) ve Recon3D dışındakiler dahil tüm İngilizce ChEBI adları. Yazım farkları (büyük/küçük harf, noktalama, asit/-at, tuz) yok sayılır; konum numarası, zincir uzunluğu, α/β, D/L ve R/S korunur.
- Ad tam olarak tek bir Recon3D metabolitine aitse o metabolit seçilir, model kararsız olsa bile (`source=dictionary`).
- Ad sözlükte başka bir bileşiğe aitse, birden fazla metabolite uyuyorsa ya da hiçbir sözlükte yoksa sonuç `REVIEW` olur.

| Set / ChEBI | AUTO payı | AUTO'nun etiketle uyumu | Etiketle uyuşmayan AUTO (adet) | Recon3D ID'si olmayan adlardan AUTO |
|---|---|---|---|---|
| Set 1 / açık | 90.0% → 88.6% | 98.7% → **99.5%** | 14 → 5 | 9.2% → **4.4%** |
| Set 1 / sözlük dışı | 81.4% → 66.1% | 97.4% → **98.9%** | 26 → 9 | 9.2% → **3.3%** |
| Bağımsız / açık | 79.5% → 71.9% | 96.2% → **99.0%** | 13 → 3 | 7.1% → **2.1%** |
| Bağımsız / sözlük dışı | 68.7% → 42.2% | 94.3% → **97.3%** | 17 → 5 | 6.9% → **1.3%** |
| Yeni / açık | 81.4% → 75.0% | 98.0% → **98.6%** | 3 → 2 | 7.6% → **3.1%** |
| Yeni / sözlük dışı | 76.1% → 46.3% | 95.1% → **97.7%** | 7 → 2 | 7.5% → **2.3%** |

"Yeni" set (`build_fresh_testset.py`), kurallar yazılıp dondurulduktan sonra ölçülen, daha önce hiçbir analizde kullanılmamış adlardır. Bu ölçümden sonra tek bir kural eklendi (`isomer_not_stated_in_recon`); sonucu yalnızca bir adda değiştirdi (`cis-Vaccenic acid`: `AUTO` → `REVIEW`). Aşağıdaki "bulunamayan adlar" düzeltmesi sırasında bu setteki adlara da bakıldı; artık o da "hiç görülmemiş" sayılmaz.

**Kalan uyuşmazlıkların elle incelemesi (ChEBI açık, üç set birlikte):**
- Recon3D'de olan adlarda 1.538 `AUTO`'nun 10'u etiketle uyuşmuyor (uyum %99.3). Onunda da yazılan ad önerilen metabolitin adıyla aynı; yanlış olan etiket. Örnek: `CREATININE` için kreatin ID'si, `N-acetyl-seryl-aspartate` için aspartat ID'si.
- Recon3D ID'si olmayan adlardan gelen 127 `AUTO`'da da ad ile metabolit aynı bileşiği gösteriyor (`Propionate`, `Prostaglandin D2`, `Midazolam`); Recon3D'de ID bağlantısı eksik. Birkaçı sınıf düzeyinde (`myristoleic acid` → C14:1) ya da Recon3D kopyası.
- Yani bu 1.665 `AUTO` içinde açık bir yanlış eşleşme bulunmadı.

**Sonradan bulunan hata:** 227 adlık bir meme kanseri listesinde `Homocysteic acid → hcys__L` (L-Homocysteine) `AUTO` aldı. ChEBI homosistein anyonuna "L-homocysteate" adını da veriyor; asit ve -at biçimleri aynı sayıldığı için ad, farklı bir bileşik olan homosisteik asitle çakışıyordu. `NameEvidence._acid_clash` artık asit adı ChEBI'de sistematik adı farklı bir bileşiğe aitse eşleşmeyi `REVIEW`'a gönderir. Yukarıdaki tablo bu düzeltmeyle yeniden ölçüldü ve değişmedi. Yani tablo her hatayı yakalamaz; `AUTO` da hatasız değildir.

**Recon3D'de olduğu hâlde bulunamayan adlar:** Aynı listede birkaç ad kaçıyordu. Nedenlerin çoğu Recon3D'nin eksik adları:
- *ChEBI bağlantısı olmayan metabolitler:* `Epinephrine`, Recon3D'de yalnızca "Adrenaline". `NameEvidence.bridge` artık aynı ChEBI bileşiğinin öteki adları üzerinden bağlar. Bu bağ yalnızca ChEBI iki adı da tam olarak aynı bileşikler için kullanıyorsa `AUTO` olur; daha gevşek bağ (stereo farkı, daha geniş ad) `REVIEW` önerisidir (`related_dictionary_name`).
- *Yalnızca kısaltması olan metabolitler:* "Crtsl c", "Tststerone c", "Melatn c". `nomenclature.py` 10 tanesine açık adını verir (kortizol, testosteron, progesteron, aldosteron, melatonin...). Bundan önce bu adların hiçbiri `AUTO` olmuyordu.
- *Bir harflik yazım hatası* (`Olic acid`) yalnızca öneri üretir (`possible_typo:ocdcea,fol`): bir harf bazen gerçekten başka bir bileşiktir.

Bu düzeltmeler üç sette Recon3D ID'si olmayan adlardan gelen `AUTO`'yu 115'ten 127'ye çıkardı; eklenenler ad olarak incelendi, hepsi aynı bileşik.

**Sınırlar:**
- İnceleme adlara bakılarak yapıldı, yapı (InChI) karşılaştırması değil.
- Kuralları set 1 ve bağımsız set yönlendirdi. Yeni set küçük (188 in-Recon ad), bu yüzden tek başına "%99+" iddiasını kanıtlamaz.
- Etiketler ve sözlük aynı ChEBI ID'lerine dayanıyor; Recon3D'nin yanlış bir ChEBI bağlantısı ikisinde birden hataya yol açar ve bu testte görünmez.
- **Bedeli:** Sözlükte olmayan adlar artık `REVIEW`'a düşer, model haklı olsa bile. "Sözlük dışı" satırları bunun en kötü hâlidir: test edilen adların hepsi sözlükten silinmiştir.

```bash
.venv/bin/python scripts/data/build_real_testset.py collect   # ~10 dk, MetaboLights web servisi (devam ettirilebilir)
.venv/bin/python scripts/data/build_real_testset.py label     # çevrimdışı, data/real_test.csv
.venv/bin/python scripts/eval/eval_real.py                    # results/eval_real_<zaman>.json, data/real/errors_<rejim>.csv
# Bağımsız set (5e)
.venv/bin/python scripts/data/build_real_testset.py collect --tag holdout --seed 12 --exclude-studies data/real/scanned_studies.json
.venv/bin/python scripts/data/build_real_testset.py label --tag holdout --exclude-names data/real_test.csv
.venv/bin/python scripts/eval/eval_real.py --real-csv data/real_holdout.csv [--no-query-rules]
# Nükleotid adları (5f)
.venv/bin/python scripts/eval/eval_nucleotides.py
# Aday listesi hücreleri (5h)
.venv/bin/python scripts/eval/eval_candidate_lists.py
# AUTO doğruluğu (5i); parçalar yan yana çalıştırılabilir: --sets fresh --regimes on
.venv/bin/python scripts/data/build_fresh_testset.py
.venv/bin/python scripts/eval/eval_auto_accuracy.py
```

### 5j. Hazır eşleme dosyalarıyla karşılaştırma (`compare_mappings.py`)

(`test_compare/`, `test_sets/` ve `breastcancer_test.csv` Metabolitics deposundan alındı ve git'te yok.) `test_compare/` içindeki üç dosya ad → Recon3D sözlüğü. (`hmdb`, `kegg`, `cheBl` ve `pubChem` dosyaları ID eşliyor; ad sorulamadığı için karşılaştırmaya girmiyor.) Ölçüm: göndericinin verdiği ID'nin Recon3D'ye çıktığı 1.847 gerçek ad (set 1 + bağımsız + yeni).

| Yöntem | Cevap verdiği ad | Etiketle uyum | Uyuşmayan |
|---|---|---|---|
| **reconcile.py (`AUTO`)** | **1.538 (83.3%)** | **99.3%** | **10** |
| new-synonym-mapping | 1.398 (75.7%) | 96.4% | 50 |
| refmet_recon3d | 386 (20.9%) | 85.2% | 57 |
| toy-mapping | 109 (5.9%) | 86.2% | 15 |

- Yeni sette (188 ad) `new-synonym-mapping` daha çok ada cevap veriyor (86.2%, bizde 75.0%) ama daha çok yanılıyor (uyum 96.3%, bizde 98.6%).
- Sözlük hatalarına örnek: `L-Ornithine` → D-Ornithine, `Glycerol` → (S)-Glycerate, `Riboflavin` → FMN, `Acetic acid` → Acetyl-Glycine.
- Karşılaştırma tam tarafsız değil: set 1 ve bağımsız set bizim kurallarımızı yönlendirdi, etiketler de bizim sözlüğümüz gibi ChEBI'ye dayanıyor.

```bash
.venv/bin/python scripts/eval/compare_mappings.py labels                        # etiketli gerçek adlar
.venv/bin/python scripts/eval/compare_mappings.py names breastcancer_test.csv   # results/compare_<dosya>.csv
```

### 5k. Metabolitics ad eşlemesiyle karşılaştırma (`compare_metabolitics.py`)

Metabolitics'in ad eşleme adımı (yerel sözlük + RefMet) pipeline'dan ayrılıp aynı adlarda çalıştırıldı.

| | Metabolitics | reconcile.py (`AUTO`) |
|---|---|---|
| 1.847 etiketli ad: cevap verdiği | **88.5%** | 83.3% |
| 1.847 etiketli ad: etiketle uyum | 94.4% | **99.3%** |
| Meme kanseri listesi (227 ad, elle değerlendirme): eşleşen / yanlış | 152 / 16 | 133 / 0 |

RefMet adımının sözlüğü (`refmet_recon3d.json`) adları formüle göre eşlemiş görünüyor, bu yüzden izomerleri karıştırıyor (`Benzocaine` → fenilalanin). Ayrıntılar ve sınırlar: `results/metabolitics_karsilastirma.md`.

---

## 6. Proje Dosya Yapısı

Kökte yalnızca giriş noktası (`reconcile.py`) ve README bulunur. Kütüphane kodu `plain_to_recon/` paketinde, çalıştırılabilir betikler `scripts/` altında; veri, model ve sonuç klasörleri kökte kalır. Betikler her dizinden çalıştırılabilir (`.venv/bin/python scripts/eval/eval_real.py`); yollar proje köküne göre çözülür (`plain_to_recon/paths.py`).

```text
plain_to_recon/                        (proje kökü)
├── reconcile.py                       # Çıkarım giriş noktası (CLI + Reconciler kütüphane sınıfı)
├── README.md
├── yenilikler.md                      # Son değişiklikler ve güncel sonuçlar
├── requirements.txt                 # Sabitlenmiş bağımlılıklar (torch, transformers, huggingface_hub, numpy)
├── plain_to_recon/                    # Kütüphane
│   ├── paths.py                       # Proje kökü (data/, models/, results/, curation/)
│   ├── recon_loader.py                # Recon3D yükleme, kompartman tekilleştirme, isim temizleme
│   ├── chem_normalizer.py             # Kimyasal normalizasyon ve varyant genişletme
│   ├── chem_markers.py                # Kimyasal tür belirteçleri ve ödül/ceza puanlaması
│   ├── nomenclature.py                # Kısaltma adlı nükleotitler ve hormonlar için tam adlar
│   ├── prefilter.py                   # Çoklu k-mer (2,3,4) TF-IDF ön filtresi
│   ├── dense_retriever.py             # SapBERT Bi-Encoder ve fp16 Recon3D embedding önbelleği
│   ├── stage1_hybrid.py               # 1. Aşama (2 Dense : 1 Sparse + ChEBI sinonimleri)
│   ├── stage2.py                      # CE puanlayıcı + kalibratör özellikleri
│   ├── stage3_assigner.py             # Kalibratörler (ListwiseNullCalibrator) + eşikli Hungarian
│   ├── input_filter.py                # Ön filtre: "_" / "^" olarak bozulmuş "," / "'" karakterlerini düzeltir
│   ├── query_rules.py                 # Ad temizleme (GC-MS, m/z–RT, peptit), stereo varsayılanı, aday listesi ayırma
│   ├── review_policy.py               # AUTO / REVIEW / UNMATCHED kararı ve inceleme nedenleri
│   ├── name_evidence.py               # Ad kontrolü: yazılan ad gerçekten önerilen metabolitin adı mı
│   ├── wrong_links.py                 # Recon3D'nin başka bileşiğe giden ChEBI numaraları ve adları (sözlük ve ad kontrolü kullanır)
│   ├── curation.py                    # Küratör kararları deposu ve içe aktarma
│   └── hub.py                         # Eksik CE ağırlıklarını Hugging Face'ten indirir (sabit commit)
├── scripts/
│   ├── data/
│   │   ├── fetch_kegg_compounds.py    # KEGG bileşik adları -> data/kegg_compounds.tsv (git'te yok)
│   │   ├── build_chebi_synonyms.py    # ChEBI names.tsv.gz -> offline Recon3D sinonim tablosu (v1)
│   │   ├── fetch_external.py          # Uzman test setleri ve sözlük kaynakları -> data/external/ (git'te yok)
│   │   ├── build_synonyms_v2.py       # Genişletilmiş sözlük: ChEBI, VMH, HMDB, LIPID MAPS, SwissLipids, RefMet
│   │   ├── build_synonyms_v3.py       # v2 + ek adı olmayan 417 metabolite kaynak/kural adları; Claude'un adları ayrı dosyaya
│   │   ├── build_synonyms_v4.py       # v3 + 2.797 metabolitin hepsinin Recon3D kodu ve adı
│   │   ├── build_recon301.py          # Yalnızca Recon3D 3.01'de olan bileşikler, ikiz kayıt listesi ve sözlük v5
│   │   ├── fix_real_labels.py         # MetaboLights etiketlerinin düzeltilmiş sürümü (gerekçeleriyle)
│   │   ├── build_expert_testsets.py   # Uzman grupların etiketlediği dört test seti
│   │   ├── build_test_dataset.py      # test_1000 üreticisi (tarihsel)
│   │   ├── build_eval_splits.py       # Dev/test ayrımı, tekrar sorgular, doğrulanmış tuzaklar
│   │   ├── build_fresh_testset.py     # Üçüncü gerçek set: hiç incelenmemiş adlar (çevrimdışı)
│   │   └── build_real_testset.py      # MetaboLights'tan gerçek ad + ID toplama ve etiketleme
│   ├── train/
│   │   ├── prepare_ce_data.py         # Sızıntısız Cross-Encoder verisi
│   │   ├── prepare_listwise_data.py   # Listwise (1 pos + 7 hard neg) grupları
│   │   ├── train_cross_encoder.py     # BCE Cross-Encoder eğitimi
│   │   ├── train_ce_listwise.py       # Listwise (InfoNCE + BCE) Cross-Encoder eğitimi
│   │   └── fit_calibrator.py          # Üretim kalibratörü + tau; --test-check-only
│   ├── eval/
│   │   ├── eval_protocol.py           # Düzeltilmiş sentetik protokol (ChEBI full/holdout/off)
│   │   ├── eval_real.py               # Gerçek setlerde değerlendirme + hata dosyaları
│   │   ├── score_real.py              # Gerçek setlerin her adını puanlayıp kaydeder
│   │   ├── threshold_curve.py         # AUTO / REVIEW / UNMATCHED eşik eğrisi
│   │   ├── compare_claude_map.py      # Claude ile yapılmış tümör atlası eşlemesiyle karşılaştırma (15 kohort; Recon3D 3.01, Human-GEM, KEGG)
│   │   ├── compare_metabolitics.py    # Metabolitics ad eşlemesiyle karşılaştırma (5k)
│   │   ├── compare_mappings.py        # Hazır eşleme dosyalarıyla karşılaştırma (5j)
│   │   ├── check_lipids.py            # Lipit adımı ve formül kontrolü açık ve kapalı: atlas adları ve sekiz etiketli set
│   │   ├── eval_versions.py           # Eski/yeni sözlük ve REVIEW'lu/REVIEW'suz mod, sekiz sette
│   │   ├── eval_auto_accuracy.py      # AUTO doğruluğu: eski kural / ad kontrolü
│   │   ├── eval_nucleotides.py        # Nükleotid adlarına hedefli test
│   │   ├── eval_candidate_lists.py    # "A;B;C" aday listesi hücreleri
│   │   └── eval_stage3_e2e.py         # Tarihsel uçtan uca kıstas (compute_ece buradan da kullanılır)
│   ├── experiments/                   # Tarihsel 1.–2. aşama deneyleri
│   │   ├── demo_prefilter.py
│   │   ├── eval_prefilter.py
│   │   ├── eval_hybrid_stage1.py
│   │   └── eval_stage2_e2e.py
│   └── release/
│       └── upload_to_hub.py           # CE + kalibratörü Hugging Face'e yükler (model kartıyla)
├── models/                           # git'te yalnızca kalibratör; ağırlıklar Hugging Face'ten iner
│   ├── ce_listwise_v2/                 # Düzeltilmiş veriyle eğitilmiş CE (varsayılan; HF: lalettayin48/plain-to-recon-ce)
│   └── calibrator_ce_listwise_v2.json  # Kaydedilmiş ListwiseNullCalibrator + tau + metadata
├── data/
│   ├── Recon3D.json
│   ├── eval_queries.csv              # Dev/test + dup + decoy değerlendirme sorguları
│   ├── real_test.csv                 # Gerçek dünya seti (MetaboLights, 1.227 in-Recon ad)
│   ├── real_holdout.csv              # Bağımsız gerçek set (80 yeni çalışma, görülmemiş adlar)
│   ├── real_fresh.csv                # Üçüncü gerçek set (188 in-Recon + 2.000 Recon3D dışı ad)
│   ├── real_{test,holdout,fresh}_v2.csv  # Aynı üç set, 72 adın etiketi düzeltilmiş (fix_real_labels.py; eval_versions.py bunları kullanır)
│   ├── chebi_names.tsv.gz            # Tüm ChEBI adları (ad kontrolü için; CC BY 4.0)
│   ├── real/                         # Ham MAF satırları, puanlanmış adlar, hata dosyaları
│   ├── recon3d_synonyms_v2.json      # Genişletilmiş sinonim sözlüğü (v2)
│   ├── recon3d_synonyms_v3.json      # v2 + 417 metabolit daha, yanlış bileşik adları çıkarılmış
│   ├── recon3d_synonyms_v4.json      # v3 + her metabolitin Recon3D kodu ve adı: 2.797 metabolit (`--recon bigg` ile varsayılan)
│   ├── recon3d_synonyms_v5.json      # v4 + yalnızca 3.01'de olan 1.273 bileşik (varsayılan)
│   ├── recon3d_301_extra.json        # Bu bileşikler: kod, ad, formül, kompartman
│   ├── recon3d_301_twins.csv         # Eklenmeyen 76 kayıt: listede başka kodla zaten var
│   ├── recon3d_names_claude.json     # Claude'un elle yazdığı 460 ad, uzman kontrolünden geçmedi (yalnızca --claude-names ile)
│   ├── recon3d_chebi_synonyms.json   # Offline ChEBI sinonim tablosu (v1)
│   ├── external/                     # git'te yok: indirilen kaynaklar ve uzman test setleri
│   ├── recon3d_sapbert_fp16.npz      # Önceden hesaplanmış Recon3D vektörleri (BiGG); recon3d_301_sapbert_fp16.npz: 3.01 ile
│   ├── test_1000.csv                 # Tarihsel held-out test seti
│   ├── kegg_compounds.tsv            # git'te yok: fetch_kegg_compounds.py ile indirilir
│   └── ce_*.jsonl                    # git'te yok: KEGG'den üretilen eğitim dosyaları (prepare_*_data.py)
├── results/                          # Değerlendirme JSON çıktıları
├── curation/                         # Küratör kararları (ilk --import-decisions ile oluşur)
└── backups/                          # Yeniden yapılandırma öncesi kaynak yedeği (silinebilir)
```

### Temel Komutlar
```bash
# Eşleştirme
.venv/bin/python reconcile.py --names "Palmitoyl-CoA" "Grape sugar" "Caffeine"
.venv/bin/python reconcile.py metabolitler.csv --column name -o eslesmeler.csv

# Gerçek veride değerlendirme ve eşik eğrisi
.venv/bin/python scripts/eval/eval_real.py
.venv/bin/python scripts/eval/score_real.py && .venv/bin/python scripts/eval/threshold_curve.py
.venv/bin/python scripts/eval/eval_auto_accuracy.py            # AUTO doğruluğu (5i)

# Sentetik protokol ve kalibratör
.venv/bin/python scripts/eval/eval_protocol.py --chebi all
.venv/bin/python scripts/train/fit_calibrator.py --test-check-only

# 1. Aşama hızlı demo (tarihsel)
.venv/bin/python scripts/experiments/demo_prefilter.py "Palmitoyl-CoA" "D-Glucose 6-phosphate"
```

---

## 7. Sonraki Adımlar (Yol Haritası)

1. **Sinonim Kapsamını Genişletme:** ChEBI şu an Recon3D'nin anotasyonlu 1.681 metabolitinden yalnızca 784'ünü kapsıyor; **MetaNetX / HMDB / BioCyc** sinonimleri de aynı offline tabloya eklendiğinde kalan ~900 anotasyonlu metabolit de kapsanarak doğruluk **%97–98+** bandına taşınabilir. *(Not: bu kaynaklar da KEGG adlarını içerir; etkisi `eval_protocol.py`'nin `holdout` moduyla ölçülmeli, `test_1000` üzerindeki ham artış yanıltıcı olur.)*
2. **Son Kullanıcı CPU Paketlemesi:** `SapBERT` Bi-Encoder ve `ce_listwise` Cross-Encoder modellerini **ONNX INT8**'e (veya damıtılmış 22M `MiniLM` öğrencisine) dönüştürüp GPU olmadan ortalama dizüstü bilgisayar CPU'sunda hız doğrulaması yapmak.
3. ~~**CLI / Kütüphane Arayüzü**~~ — `reconcile.py` ile tamamlandı (bkz. Hızlı Kullanım).
4. **Gerçek veriyle kalibrasyon kontrolü:** Kalibratör, testle aynı kaynaktan gelen dev setinde eğitildi. Gerçek bir çalışma listesinden küçük, etiketli bir set ile kalibrasyon ve `tau` yeniden doğrulanmalı (`fit_calibrator.py` aynı formatta `eval_queries.csv` satırlarıyla çalışır).
