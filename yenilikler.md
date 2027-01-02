# Yenilikler (22 Aralık 2026 – 2 Ocak 2027)

Sunumdan sonra yapılanlar. Kısa özet:

- **Sözlük genişledi:** 784 metabolitin 10.570 ek adı vardı, şimdi 2.163 metabolitin 27.963 ek adı var. 29 Aralık'tan beri 2.797 metabolitin hepsi Recon3D kodu ve adıyla da sözlükte (v4). Claude'un elle yazdığı 460 ad ayrı bir dosyada ve varsayılan olarak kapalı (bölüm 2).
- **Dört yeni test seti eklendi.** Etiketleri bizim sözlüğümüzden değil, metabolik modelleme gruplarından geliyor. Sonuncusu (Metabolon) modele hiç dokunulmadan ölçüldü.
- **MetaboLights etiketleri düzeltildi:** 1.847 adın 72'sinde "doğru cevap" yanlıştı. Bu rapordaki MetaboLights sayıları düzeltilmiş etiketlerle (bölüm 1).
- **REVIEW'suz yeni bir mod eklendi ve 29 Aralık'ta varsayılan yapıldı.** REVIEW'lu hali `--review` ile duruyor.
- **Aday listesi Recon3D 3.01'i kapsıyor (2 Ocak):** 1.273 bileşik eklendi, eski davranış `--recon bigg` ile duruyor (bölüm 2).
- **Lipitler artık modelden önce kurallarla okunuyor (2 Ocak):** Recon3D'de yalnızca sınıfı bulunan lipitler `CLASS_ONLY` etiketiyle sınıf kaydına bağlanıyor; bu, kesin eşleşme sayılmıyor (bölüm 3).
- **Eşleşme sayısı arttı:** varsayılan modda eşleşen ad oranı MetaboLights'ta %93,3'ten %95,4'e, yeni setlerin zor adlarında %66,4'ten %79,9'a çıktı; etiketle uyum %98,4 → %98,7 ve %92,7 → %94,5. REVIEW'lu modda onaylı eşleşmeler (AUTO) %84,9 → %90,4 ve %52,6 → %68,1; uyum %98–99'da kaldı.

---

## 1. Doğru cevaplar (ground truth) nereden geliyor?

### Eğitimde kullanılanlar

Eğitim verisi "aynı bileşiğin iki adı" biçiminde örneklerden oluşuyor. Toplam 12.213 eğitim ve 1.276 doğrulama örneği var.

| Kaynak | Eğitim örneği | Doğru cevabı kim belirledi? |
|---|---:|---|
| KEGG COMPOUND: aynı bileşiğin farklı adları | 5.996 | KEGG uzmanları (Kanehisa Laboratories) |
| KEGG adı → Recon3D metaboliti | 226 | KEGG uzmanları; bağlantı Recon3D'nin kendi KEGG numarasıyla |
| Recon3D adının kurallı yazım farkları | 2.151 | Bizim kurallarımız (sentetik) |
| Recon3D adının bozulmuş hali (yazım hatası vb.) | 3.200 | Bizim üretecimiz (sentetik) |
| Recon3D adının kendisi | 640 | Recon3D / BiGG |

- Örneklerin yaklaşık yarısı uzman kaynaklı, yarısı sentetik.
- `test_1000.csv` içindeki 1.000 metabolit, bunların KEGG kayıtları ve `eval_queries.csv` adları eğitime konmadı.
- KEGG'in lisansı dağıtıma izin vermediği için bu dosyalar git'te yok.

### Testte kullanılanlar

| Set | Recon3D'de olan ad | Doğru cevabı kim belirledi? | Güvenilirlik |
|---|---:|---|---|
| `test_1000.csv`, `eval_queries.csv` | 1.000 (600 KEGG, 400 sentetik) | KEGG uzmanları + bizim üretecimiz | Eski ve kısmen yapay; ana sonuç olarak kullanmıyoruz |
| MetaboLights (3 set) | 1.800 (ilk etiketlerle 1.847) | Veriyi yükleyen araştırmacının yazdığı ChEBI/HMDB numarası | Gerçek adlar. 72 etiketi Claude düzeltti; uzman kontrolünden geçmedi |
| Breast_Cancer_v3 | 227 ad (tamamı) | Claude değerlendirdi | **Uzman kontrolünden geçmedi** |
| **YENİ: Parkinson çalışmaları** (metaPD) | 448 | Recon3D'yi geliştiren araştırma grubu (Thiele / Fleming) | Uzman grup |
| **YENİ: Besin tabloları** (USDA, Frida) | 218 | Aynı grup | Uzman grup |
| **YENİ: Human-GEM** | 2.723 (803 zor, 1.920 kolay) | Human-GEM ekibi (SysBioChalmers) | Uzman grup; bazı bağlantılar otomatik kurulmuş olabilir |
| **YENİ: Metabolon** (laboratuvar kataloğu) | 354 | Recon3D'yi geliştiren araştırma grubu (Thiele) | Uzman grup; kısmen elle yapılmış, iki taraftan kontrol edilmiş. 14 etiketi hatalı bulduk |

Yeni setler hakkında bilinmesi gerekenler:

- **Uzman etiketi de hatasız değil.** Örnek: Parkinson setinde "3-Hydroxybutyric acid", Recon3D'de adı pristanoyl-CoA olan kayda (CE5126) bağlanmış.
- **Kısmen tanıdıklar.** Parkinson setindeki 448 adın 357'si eski listelerimizde de geçiyor. Adlar yeni değil, etiketi veren farklı.
- **Human-GEM'i ikiye ayırdık.** 1.920 ad Recon3D'deki adla aynı (kolay), 803 ad farklı yazılmış (zor). Asıl ölçü zor adlardır. Birlikte, Recon3D dosyamızdaki 2.797 metabolitin 2.729'unu kapsıyorlar.
- **Metabolon seti** gerçek laboratuvar adlarından oluşuyor ("butyrylcarnitine (C4)", "N-stearoyl-sphingosine (d18:1/18:0)*" gibi). 1.207 adın 354'ünde BiGG dosyamızda bulunan bir kimlik var; kalan 853'ü "Recon3D'de yok" demek değil. 354 adın 94'ünün doğru cevabı eski setlerin hiçbirinde yoktu.
- **Metabolon etiketlerini molekül yapısıyla denetledim.** Tablo her ad için yapıyı da veriyor. 14 etiket kendi satırındaki yapıyla çelişiyor; örneğin "o-cresol sulfate" p-cresol sulfate kaydına bağlanmış. Listeyi modelin cevaplarını görmeden sabitledim, gerekçeleri `build_expert_testsets.py` içinde (`CONTRADICTED`).
- Eğitim verisinde de geçen adlar (Human-GEM): zor 803'ün 112'si, kolay 1.920'nin 1.098'i.
- **Kullandığımız Recon3D dosyası BiGG'den geliyor (2.797 metabolit) ve her şeyi içermiyor.** Human-GEM'de 1.245 ada, bu dosyada bulunmayan bir Recon3D kimliği yazılmış; bunların 1.239'u VMH'de var. Raporda bunları "Recon3D'de yok" diye saydık; doğrusu "BiGG dosyasında yok".
- **Düzeltme (27 Aralık):** İlk sürümde, bir satırda iki kimlik yazılıysa ("CE4827;c226coa") ad yanlışlıkla "yok" sayılıyordu. Human-GEM'de 25, besin setinde 1 ad etkilenmişti. Düzelttim ve bu iki seti yeniden ölçtüm.
- Bu dosyalar `data/external/` altında ve git'e girmiyor. İki betikle yeniden kurulabilir (bölüm 7).

### MetaboLights etiketlerinin düzeltilmiş sürümü (27 Aralık)

Yeni dosyalar `data/real_test_v2.csv`, `real_holdout_v2.csv` ve `real_fresh_v2.csv`. İlk dosyalar değişmedi. Satırlar ve sıraları aynı; yeni `label_note` sütunu neyin neden değiştiğini yazıyor.

Yanlış etiketlerin iki kaynağı var:

- **Recon3D'nin yanlış numarası.** Örnek: "CREATININE" kreatine, "Fructose-1P" fruktoza bağlanmıştı.
- **Araştırmacının yazdığı yanlış numara.** Örnek: "Ala-Ala" için triptamin, "Dipivefrin" için biliverdin numarası girilmiş.

1.847 adın 72'sinin etiketi değişti: 25'ine doğru cevap yazıldı, 47'sinin Recon3D'de karşılığı yok. Geriye 1.800 ad kaldı.

Bu tablo, aşağıdaki biopterin düzeltmesinden önceki cevaplarla:

| Aynı cevaplar (v3) | İlk etiketlerle | Düzeltilmiş etiketlerle |
|---|---:|---:|
| AUTO: eşleşen / doğru | %88,2 / %99,0 (16 uyumsuz) | %90,4 / %99,9 (2 uyumsuz) |
| REVIEW'suz mod: eşleşen / doğru | %93,2 / %97,6 (41) | %95,3 / %98,7 (23) |
| Metabolitics: eşleşen / doğru | %88,5 / %94,4 (91) | %89,6 / %95,1 (79) |

- **Bu artış model iyileşmesi değil.** Sistem aynı cevapları verdi, yalnızca cevap anahtarı düzeldi.
- **Denetim:** Numaraları MetaNetX ile karşılaştırdım; doğrulanmayan 248 adı okudum. Adların kendisini de etiketle karşılaştırdım: ChEBI'de bulunanları otomatik, kalan 537'sini okuyarak. Yalnızca sistemin ayrıldığı adlara bakmadım, çünkü bu sonucu lehimize çevirirdi.
- **Sınır:** Kararları Claude verdi, bir uzman kontrol etmedi. Yük farkları, tuzlar ve izomeri belirsiz adlar ("DL-Alanine" gibi) olduğu gibi kaldı.
- **2 AUTO uyumsuzluğundan biri gerçek hataydı ve düzeltildi:** "(6R)-L-erythro-6,7-dihydrobiopterin" 7,8-dihidrobiopterine bağlanıyordu; ilk etiketler bunu gizliyordu (bölüm 2). Kalan tek uyumsuzluk "caproate (6:0)": Recon3D'de iki kez kayıtlı.
- **İki ad daha tartışmalı:** "Phenyl acetate" ve "4-Hydroxyphenyl acetate" AUTO ile fenilasetik asit türevlerine gidiyor. Verilen numaralar ise esterlere ait, onlar da Recon3D'de yok.
- **Denetlenmeyen taraf:** Recon3D karşılığı yok sayılan adlarda eksik etiket olabilir. MetaNetX bir kısmını Recon3D'ye bağlıyor. Bunlar başarı oranlarına girmiyor.

---

## 2. Sözlük genişletme

Genişletme iki adımda yapıldı. İlk adım (v2) aşağıda; ikinci (v3) ve üçüncü adım (v4) bu bölümün devamında. Varsayılan artık v4. Eski sözlükler duruyor ve `--dictionary v1`, `v2` ya da `v3` ile kullanılabiliyor.

| Kaynak | Eklenen ad | Ad eklenen metabolit | Kim hazırlıyor? |
|---|---:|---:|---|
| HMDB | 9.938 | 1.130 | Wishart grubu, Alberta Üniversitesi |
| ChEBI (yeni bağlantılar) | 4.813 | 1.111 | EMBL-EBI |
| LIPID MAPS | 449 | 248 | LIPID MAPS konsorsiyumu |
| VMH | 440 | 440 | Recon3D'yi geliştiren grup |
| SwissLipids | 112 | 72 | SIB İsviçre Biyoinformatik Enstitüsü |
| RefMet | 77 | 75 | Metabolomics Workbench |

HMDB, ChEBI, LIPID MAPS ve SwissLipids adları doğrudan indirilmedi. Hepsi, veritabanlarını birbirine bağlayan MetaNetX 4.5 dosyasından geldi. O dosyadaki KEGG ve BioCyc satırları kullanılmadı.

**Yanlış ad girmesin diye konan kurallar.** Şu adlar sözlüğe alınmıyor:

- Kaynaklarda birden fazla bileşiğe verilen adlar (10.076 kayıt elendi).
- Eski sözlükte başka bir metabolite ait olan adlar (857).
- İzomeri belirtmeyen adlar, Recon3D'de iki izomer de varsa (121). Örnek: "DL-Serine" yalnızca D-serine bağlanamaz.
- Serbest molekül adı, ama kayıt proteine bağlıysa (50). Örnek: "5-Hydroxylysine" prokolajen değildir.
- Formülü farklı bir metabolitin adı olanlar (19).
- Cis/trans konumu, aynı formüllü başka bir metabolitin kendi adında geçenler (41 kayıt). Örnek: "13-cis-retinoyl glucuronide", Recon3D'deki 13-cis kaydına aittir, 13-cis olmayana değil.

### v2'nin etkisi (REVIEW'lu mod, onaylı eşleşmeler)

| Test seti | Ad | v1: eşleşen | v2: eşleşen | Uyum (v1 → v2) |
|---|---:|---:|---:|---:|
| MetaboLights (3 set) | 1.800 | %84,9 | **%90,6** | %99,8 → %99,8 |
| Parkinson | 448 | %70,5 | **%83,0** | %99,4 → %99,2 |
| Besin tabloları | 218 | %53,2 | **%55,5** | %96,6 → %96,7 |
| Human-GEM, zor adlar | 803 | %42,5 | **%63,0** | %97,7 → %97,6 |
| Human-GEM, tamamı | 2.723 | %81,8 | **%87,8** | %99,6 → %99,5 |

- MetaboLights'ta uyumsuz ad sayısı 3'ten 4'e çıktı (düzeltilmiş etiketlerle; ilk etiketlerle 10'dan 16'ya).
- Human-GEM'in zor adlarında 12 AUTO eşleşmesi etiketle uyuşmuyor. Benim okumama göre 8'i Recon3D'de iki kez kayıtlı ya da eş anlamlı bileşikler, 4'ünde ad izomeri belirtmiyor.
- **Düzeltilen hata:** "4-oxo-13-cis-retinoate" 13-cis olmayan kayda gidiyordu, çünkü VMH bu adı o kayda yazmış. Yeni cis/trans kuralı bu tür adları eliyor. Sistem artık doğru kaydı öneriyor, ama ad sözlükte olmadığı için AUTO değil REVIEW olarak.
- Kolay adlarda beklenen oldu: 1.920 adın %98,2'si AUTO, hepsi doğru. Adın kendisi zaten sözlükte olduğu için bu, başarıdan çok sağlık kontrolüdür.
- **Kaynak kendini mi doğruluyor?** Parkinson setini etiketleyen grup VMH'yi de hazırlıyor. VMH adlarını çıkarıp yeniden ölçtüm: Parkinson setinde eşleşme %70,5'ten yine %77,7'ye çıkıyor. Yani kazancın yarıdan fazlası VMH'den bağımsız.

### İkinci adım: ek adı olmayan metabolitler (v3)

Recon3D'de 2.797 metabolit var. v2'de 1.047'sinin ek adı yoktu; sistem onları yalnızca Recon3D'deki kendi adlarıyla tanıyordu. v3 bunların 417'sine kaynaklardan ve kurallardan ad ekliyor (toplam 1.784 yeni ad). v2'deki kayıtlardan da başka bileşiğe ait 234 adı çıkarıyor (aşağıda).

| Adın kaynağı | Eklenen ad | Metabolit | Örnek |
|---|---:|---:|---|
| Peptit kuralı | 645 | 205 | Aspartyl-Lysyl-Histidine → "Asp-Lys-His" |
| Lipit kuralı | 798 | 167 | Cholesterol-Ester-Trico → "cholesteryl tricosanoate", "CE 23:0" |
| VMH'nin verdiği HMDB/ChEBI numarası | 341 | 51 | Type IH glycolipid → "H type 1 glycolipid" |

- **Denetim:** Peptit ve lipit adları ancak Recon3D'deki formülü tutuyorsa ekleniyor. Bu adların 290'i RefMet'te de var; hepsinde formül aynı.
- **Neden 2.797'nin tamamı değil?** Kalan 634 kaydın 223'ünün başka adı yalnızca Claude'un listesinde var. Öteki 411'i için ad bulamadık: 162 polisakkarit parçası ("Keratan sulfate I, degradation product 17"), 55 proteine bağlı ya da yapısı belirsiz kayıt, 61 glikolipit/lipit sınıfı, 21 "havuz" kaydı ve 108 tekil bileşik. Tekil bileşiklerin çoğunda bilinen ad zaten Recon3D adının kendisi. Tam liste: `results/synonyms_v3_missing.csv`.

**Claude'un yazdığı adlar (varsayılan olarak kapalı).** İlaç metabolitleri, safra asitleri, steroller ve folatlar için 234 metabolite 460 ad. Örnek: 15-DMT or M-III → "15-O-desmethyltacrolimus". Bir uzman kontrol etmediği için sözlükten ayrıldı. Liste `data/recon3d_names_claude.json` dosyasında; kullanmak için:

```bash
.venv/bin/python reconcile.py metabolitler.csv --claude-names -o eslesmeler.csv
```

| Test seti (AUTO) | v2 | v3 | v3 + `--claude-names` | Uyumsuz (v2 / v3 / v3 + Claude) |
|---|---:|---:|---:|---:|
| MetaboLights (1.800) | %90,6 | %90,4 | %90,4 | 4 / 1 / 1 |
| Parkinson (448) | %83,0 | %82,8 | %82,8 | 3 / 3 / 3 |
| Besin tabloları (218) | %55,5 | %56,0 | %56,0 | 4 / 4 / 4 |
| Human-GEM, zor (803) | %63,0 | %63,1 | %66,3 | 12 / 11 / 12 |
| Human-GEM, kolay (1.920) | %98,2 | %98,4 | %98,4 | 0 / 0 / 0 |

v2 sütunu, aşağıdaki düzeltmeden önce ölçüldü.

- **Kazanç küçük, çünkü bu metabolitler listelerde seyrek geçiyor.** Çoğu tripeptit, ilaç metaboliti ya da nadir lipit.
- **Claude'un listesiyle gelen artış iyimser:** O adlar, Human-GEM setindeki adların bir kısmı görüldükten sonra yazıldı.
- **Recon3D karşılığı bilinmeyen 6.510 adda** AUTO eşleşmesi 290'dan 303'e çıktı. Yeni eşleşmelere baktım: "LPC(22:6)", "SM(d18:1/22:1)" gibi, adı kayıtla örtüşen lipitler ağırlıkta. "SM 34:1" gibi kısa gösterimler birden çok bileşik anlamına gelebilir; Recon3D'de o formülde tek kayıt olduğu için ona bağlanıyor.
- **Düzeltilen yan etki:** Lipit kısaltmalarında tek harf farkı artık yazım hatası sayılmıyor ("C24:0" ile "CE 24:0" farklı bileşikler).

### Üçüncü adım: her metabolitin Recon3D kodu ve adı (v4, 29 Aralık)

v3'te 634 metabolitin hiç kaydı yoktu ve Recon3D kodları sözlükte yazmıyordu. Program Recon3D adlarını zaten ayrıca yüklüyordu, ama kodların 706'sı girdi olarak yazılınca bulunmuyordu (`ala__D`, `pi`, `ins`). v4'te 2.797 metabolitin hepsi var; her kayıt kod ve Recon3D adıyla başlıyor, ardından v3'ün adları geliyor. Bu 634 metabolitin hâlâ başka adı yok.

| Programa sorulan (varsayılan mod) | v3: doğru | v4: doğru |
|---|---:|---:|
| 2.797 kod (`ala__D`) | 2.091 | **2.797** |
| 2.797 kod, bölme ekiyle (`ala__D_c`) | 419 | **2.797** |
| 2.797 Recon3D adı | 2.762 | **2.770** |

- **Kalan 27 ad:** Recon3D aynı adı birden çok kayda vermiş ("Homocarnosine": `hmcarn` ve `HC00576`). Program aynı adlı kayıtlardan birini seçiyor ve `name_shared_with` uyarısı veriyor.
- **Kod birebir yazılmalı.** Büyük/küçük harf ayrımı olmasaydı "NAC" (N-asetil-sistein) nikotinata giderdi, çünkü nikotinatın kodu `nac`.
- **Riskli kodlar:** 54 kod aynı zamanda başka bir bileşiğin adı ya da kısaltması (`nac`, `dopa`, `ins`). Bunlar koda göre eşleşiyor ve `code_also_a_name` uyarısı alıyor; `--review` ile REVIEW oluyor.
- **Test setleri:** Sekiz sette 4 adın sonucu değişti. Dördü de Recon3D koduyla yazılmıştı; ikisi REVIEW'dan AUTO'ya geçti, ikisi varsayılan modda ilk kez eşleşti, hepsi etiketle uyumlu. Meme kanseri listesinin çıktısı birebir aynı.

### Dördüncü adım: Recon3D 3.01'in bütün bileşikleri (v5, 2 Ocak)

Kullandığımız Recon3D dosyası BiGG'den geliyor ve 2.797 bileşik içeriyor. Recon3D'yi yapan ekibin yayımladığı 3.01 sürümünde daha fazlası var; TMAO, ADMA, indoksil sülfat ve sedoheptuloz bizde yoktu.

| | Sayı |
|---|---:|
| 3.01'deki bileşik | 4.140 |
| BiGG dosyasında aynı kodla olmayan | 1.349 |
| Başka kodla zaten olan (ikiz), eklenmedi | 76 |
| **Eklenen** | **1.273** |
| Eklenenlerden ek adı olan | 505 |

- **İkizler** `data/recon3d_301_twins.csv` içinde. Eklenselerdi aynı ad iki koda birden uyardı. 10 tanesine adları okuyarak ben (Claude) karar verdim; MetaNetX'in tek saydığı ama adı farklı izomer gösteren kayıtları ayrı tuttum. Uzman kontrolünden geçmedi.
- **Ek adlar** VMH ve MetaNetX'ten (ChEBI, HMDB, LIPID MAPS, SwissLipids). Karşılaştırmalarda cevap anahtarı olan Metabolon tablosu, tümör atlası eşlemesi ve KEGG adları kullanılmadı.
- **Model yeniden eğitilmedi.**

**Karar kuralı.** Bütün bileşikleri tek listede yarıştırmak eski setlerde 19 doğru cevabı kaybettirdi. Bu yüzden her ad önce BiGG listesiyle, eskisi gibi karara bağlanıyor. 3.01'e özgü bir bileşik iki durumda seçiliyor:

1. Ad sözlükte o bileşiğe aitse ve eski listede onaylı bir cevap yoksa (bileşiğin tam adı yazılmışsa her zaman).
2. Eski liste cevapsız kaldıysa. Ad sözlükte yoksa ayrıca en az 0,90 olasılık aranıyor.

| Varsayılan mod | Önce (v4, BiGG) | Sonra (v5, 3.01) |
|---|---|---|
| Etiketli 5.543 ad (sekiz set) | %92,4 eşleşti, %98,0 doğru, 104 yanlış | %92,5 eşleşti, %97,9 doğru, 110 yanlış |
| Etiketi yalnızca 3.01'de olan Human-GEM adları, farklı yazılmış (266) | bulunamaz | %66,9 eşleşti, bunların %84,3'ü doğru |
| Aynı, Recon3D adıyla yazılmış (950, kolay) | bulunamaz | 949 doğru |
| Tümör atlası, karşılığı bilinen 458 ad | %88,2 bulundu, cevapların %99,5'i doğru | %91,0 bulundu, %99,3 doğru |

- **Metabolitics aynı atlasta** (Recon3D, karşılığı bilinen 458 ad): %77,1 bulundu, cevapların %95,9'u doğru. Yalnızca bizim doğru bulduğumuz 81, yalnızca onun doğru bulduğu 17 ad var. Karşılığı doğrulanamayan 1.656 adda ise formülü tutmayan cevap onda 5, bizde 23. Ama formül tek başına yetmiyor: formülü tutan cevaplardan yapısı farklı görünenler Metabolitics'te 173'te 73, bizde 128'de 13, Claude eşlemesinde 164'te 21 (otomatik karşılaştırma; bir kısmı yanlış alarm).
- **Gönderenin kendi cevap anahtarıyla** (Recon3D'de 383 ad): yalnızca listedeki kayıt sayılırsa Claude eşlemesi %95,8, bizim model %93,2, Metabolitics %78,6. Recon3D'de iki kez bulunan bileşikler de doğru sayılırsa %97,9, %94,8 ve %80,7. Çiftler Claude Science ile kontrol edildi: listedeki 23 çiftin 13'ü aynı, 9'u farklı, 1'i belirsiz; 2 çift eksikti. Anahtardaki 6 hatalı cevap da düzeltilince (378 ad) %99,2, %96,3 ve %81,2. Sıralama aynı; KEGG bu kontrolde yoktu, uzman onayı yok.
- **Eski setlerde tek bir adın doğru cevabı değişti:** "5,6-dihydroxyindole" (iki sette). Etiket onu dopaminokroma bağlıyor, çünkü BiGG'de kendi kaydı yoktu; yeni cevap kendi kaydı. Yeni "yanlış"lardan "Vitamin K" ve "[protein]" de etikete uymuyor ama aynı adlı kayda gidiyor.
- **Zor adlardaki %84,3, eski listedeki başarıdan düşük.** 3.01'e özgü kayıtların çoğunun ek adı yok.
- **0,90 sınırı** ve ad süzgeçleri bu setlere bakılarak seçildi; sayılar biraz iyimser olabilir.
- **Dikkat:** `recon3d_version` sütununda `3.01 only` yazan kodlar BiGG modelinde yok. Sonuçlar o modelde kullanılacaksa `--recon bigg` seçin.
- **Hız:** her ad iki listede arandığı için eşleme yaklaşık iki kat sürüyor.

### Düzeltme: sözlükteki yanlış bileşik adları (27 Aralık)

Metabolon seti iki hatalı eş anlamlı gösterdi ("argininate", "chiro-inositol"). Sözlüğün tamamını tarayınca aynı türden başka hatalar da çıktı. Sebep: **Recon3D'nin kendi kaydı bazı metabolitlere başka bileşiğin ChEBI numarasını yazmış**, o bileşiğin adları da sözlüğe gelmişti. Sistem bu adları AUTO olarak onaylıyordu:

| Yazılan ad | Eskiden (AUTO) | Şimdi |
|---|---|---|
| Penicillin G | Beta GalNAc globoside | UNMATCHED |
| HEPES (laboratuvar tamponu) | 15(R)-hydroperoxy-EPE | UNMATCHED |
| Hydroxyindoleacetic acid | 5-hydroxytryptophol | 5-Hydroxyindoleacetate (AUTO, doğru) |
| Ubiquinone-1 | Ubiquinone-10 | REVIEW |
| D-Lysine | L-Lysine | REVIEW |
| argininate, chiro-inositol | L-Arginine, Myo-Inositol | REVIEW |
| (6R)-L-erythro-6,7-dihydrobiopterin | 7,8-Dihydrobiopterin | 6,7-Dihydrobiopterin (AUTO, doğru) |
| Phloroglucinol anhydrous | 6,7-Dihydrobiopterin | UNMATCHED |

- **Yöntem:** Recon3D'nin ChEBI numaralarını MetaNetX ile, sözlük adlarını RefMet yapılarıyla karşılaştırdım. Çıkan listeyi tek tek okudum; yalnızca açıkça başka bileşik ya da ters izomer olanlar çıkarıldı. Yük farkları ve izomeri belirsiz adlar kaldı.
- **Biopterin ailesi sonradan eklendi.** Hatayı düzeltilmiş MetaboLights etiketleri gösterdi. "6,7" yazan adlar 7,8 kaydından doğru kayda taşındı. "Quinonoid dihydrobiopterin" gibi adlar ise iki kayıtta da duruyor ve REVIEW'a düşüyor: kimyaca 6,7 formunu anlatıyorlar, ama Recon3D'nin tepkime adları ve Human-GEM ekibi 7,8 kaydı için kullanıyor. Ardından sözlükte ChEBI'de bulunan 15.515 adı "MetaNetX'e göre başka bir Recon3D kaydına mı ait" diye taradım: 23 ad çıktı, biopterin dışında düzeltilmesi gereken tek ad "asp(-)" idi. Bu tarama, ait olduğu bileşik Recon3D'de bulunmayan adları yakalayamaz.
- **Liste:** `plain_to_recon/wrong_links.py`, gerekçeleriyle. Hem sözlük hem son karar adımı kullanıyor. v1 ve v2 dosyaları değişmedi. Listeyi bir uzman kontrol etmedi.
- **MetaboLights etiketleri de aynı hatadan etkilenmişti.** Bu setlerde doğru cevap, Recon3D'nin ChEBI/HMDB numaralarından üretilmişti; örneğin HEPES'in "doğru cevabı" bir yağ asidi türeviydi. Etiketlerin düzeltilmiş ikinci sürümü bölüm 1'de.

---

## 3. REVIEW'suz mod

29 Aralık'tan beri varsayılan mod bu. Kurallar ve sayılar değişmedi, yalnızca hangi modun kendiliğinden çalıştığı değişti.

```bash
.venv/bin/python reconcile.py metabolitler.csv -o eslesmeler.csv            # varsayılan, REVIEW'suz
.venv/bin/python reconcile.py metabolitler.csv --review -o eslesmeler.csv   # REVIEW'lu
```

Python'da `rec.match(adlar)` REVIEW'suz, `rec.match(adlar, review=True)` REVIEW'lu çalışır. Eski `--no-review` seçeneği de hâlâ geçerli.

Her ad ya `MATCHED` ya `UNMATCHED` olur. AUTO olanlar aynen kabul edilir. REVIEW olanlar nedenine göre karara bağlanır:

| REVIEW nedeni | Karar |
|---|---|
| Ad başka bir bileşiğe ait | Eşleşme yok (model ne kadar emin olursa olsun) |
| Ad belirli bir zincir söylüyor, kayıt ise bütün lipit sınıfının (31 Aralık) | Eşleşme yok; 2 Ocak'tan beri lipit kuralının okuduğu adlarda `CLASS_ONLY` |
| Adda sayılan izomerlerden yalnızca birinin kaydı var (31 Aralık) | O kayıt seçilir |
| Ad hiçbir sözlükte yok | Model en az %50 eminse eşleşir (`--t-model` ile değişir) |
| Sözlükteki bir addan bir harf farklı | Tek aday varsa ve model en az %50 eminse eşleşir |
| Sözlük adı gevşek biçimde bağlıyor | Model en az %25 eminse eşleşir |
| Ad iki metabolite uyuyor ya da model kararsız | En olası olan seçilir |
| `A;B;C` biçimli liste | En iyi eşleşen parça seçilir |

`review_reasons` sütunu yine dolduruluyor. Nedeni boş olan `MATCHED` satırları onaylı eşleşmelerdir; dolu olanlar modelin tahminidir.

### Sonuçlar (v3 sözlükle, Claude'un adları olmadan)

v4 ile yalnızca Human-GEM değişiyor: zor adlarda AUTO %63,1 → %63,5, REVIEW'suz mod %77,8 → %78,0; kolay adlarda REVIEW'suz mod %99,9 → %100. Yanlış sayıları aynı. Güncel tablo: `results/son_test_sonuclari.md`.

| Test seti | Yalnızca AUTO | **REVIEW'suz mod** | AUTO + tüm REVIEW önerileri |
|---|---|---|---|
| MetaboLights (1.800) | %90,4 eşleşti, %99,9 doğru | **%95,4 eşleşti, %98,7 doğru** | %97,8 eşleşti, %97,8 doğru |
| Parkinson (448) | %82,8 / %99,2 | **%90,6 / %98,3** | %94,9 / %96,0 |
| Besin tabloları (218) | %56,0 / %96,7 | **%65,6 / %95,1** | %71,6 / %92,9 |
| Human-GEM, zor (803) | %63,1 / %97,8 | **%77,8 / %92,0** | %88,8 / %86,0 |
| Human-GEM, tamamı (2.723) | %88,0 / %99,5 | **%93,4 / %97,6** | %96,7 / %95,8 |

"Doğru" burada kaynağın etiketiyle uyum demektir.

### Metabolon seti: modele dokunmadan yapılan ölçüm

Bu ölçüm yapılırken modelde, sözlükte ve kurallarda hiçbir şey değiştirilmemişti. Sözlük düzeltmesinden (bölüm 2) sonra 354 etiketli addaki sayılar aynı kaldı.

| Eşleşen / etiketle uyum (uyumsuz sayısı) | Bizim AUTO | Bizim REVIEW'suz mod | Metabolitics |
|---|---|---|---|
| Uzman etiketleri olduğu gibi (354) | %79,9 / **%99,3** (2) | **%88,4** / %96,5 (11) | %80,8 / %93,0 (20) |
| Yapıyla çelişen 14 etiket çıkınca (340) | %82,6 / **%100** (0) | **%90,6** / %97,7 (7) | %82,1 / %93,9 (17) |
| Bunlardan cevabı ilk kez gelen adlar (82) | %47,6 / **%100** (0) | **%73,2** / %88,3 (7) | %58,5 / %85,4 (7) |

- **AUTO'nun uyumsuz 2 sonucu etiket hatası:** "3-hydroxybutyrate (BHBA)" pristanoyl-CoA'ya, "ribitol" ksilitole bağlanmış; bizim cevabımız doğru.
- **Yeni adlarda kapsam belirgin düşük** (%82,6 yerine %47,6). Tanımadığı adda sistem yanlış cevap vermiyor, susuyor ya da REVIEW diyor. Tüm sette eşleşme oranının yüksek olmasında, adların çoğunun eski setlerde de geçmesinin payı var.
- **Uzman etiketi olmayan 853 ad:** AUTO 28'ine cevap verdi. Yapıya bakınca en az 2'si yanlış: "argininate" → arjinin (Metabolon'daki bileşik başka) ve "chiro-inositol" → miyo-inositol (izomeri). İkisi de sözlükteki eş anlamlı adlardan geliyordu; ölçümden sonra düzeltildi, şimdi 26 cevap veriyor.
- **Aynı 853 adda REVIEW'suz mod 96 cevap verdi:** en az 29'u yanlış bileşik, 27'si "sphingomyelin" gibi genel sınıf kaydı. Metabolitics 93 cevap verdi, en az 61'i yanlış bileşik (örneğin prednisolone → kortizon). Burada yalnızca molekül iskeleti karşılaştırıldı; izomer hataları bu sayılara girmiyor.

### Genel lipit kayıtları (31 Aralık)

REVIEW'suz mod, "ceramide (d18:1/20:0, …)" gibi zinciri belli bir lipide Recon3D'nin genel "Ceramide" kaydını veriyordu. İki kural eklendi, model yeniden eğitilmedi:

1. Ad zinciri söylüyor, kayıt ise bütün sınıfın kaydıysa eşleşme verilmez. `--review` ile öneri olarak kalır (`only_lipid_class_in_recon`). Sözlük tam bu adı o kayda bağlıyorsa sözlük geçerlidir.
2. "sphingomyelin (d18:1/14:0, d16:1/16:0)" gibi birkaç izomeri birlikte yazan adda, izomerlerden yalnızca birinin kaydı varsa o seçilir (`one_of_the_listed_isomers`).

| REVIEW'suz mod (eşleşen / doğru) | Önce | Sonra |
|---|---|---|
| Kanser setleri, bütün farklı adlar (1.794) | %43,4 / %88,4 | %42,1 / **%92,3** |
| Kanser setleri, formülü Recon3D'de hiç olmayan adlar çıkınca (1.133 farklı ad) | %64,7 / %94,0 | %64,3 / **%95,7** |
| Metabolon (354) | %88,4 / %96,5 | %88,1 / **%97,4** |

Öteki yedi etiketli sette, cevabı Recon3D'de olan adların hiçbirinin sonucu değişmedi. AUTO kararları da aynı kaldı. Kurallar kanser ve Metabolon setlerindeki hatalar görülerek yazıldı; artış bağımsız bir testle ölçülmedi. Yukarıdaki Metabolon tablosu bu kurallardan önceki ölçümdür.

### Lipit adımı: modelden önce kurallar (2 Ocak)

Lipit adı sınıfını ve yağ asitlerini kendisi söylüyor. Yeni adım (`plain_to_recon/lipid_rules.py`) bunları okuyup sırayla şunlara bakıyor:

| Recon3D'de ne var? | Cevap | Örnek |
|---|---|---|
| Lipidin kendisi | `MATCHED` | `PC(16:0/0:0)` → `pcholpalm_hs` |
| Adda sayılan birkaç lipitten biri | `ONE_OF_SEVERAL` | `sphingomyelin (d18:1/14:0, d16:1/16:0)` → `sphmyln18114_hs` |
| Yalnızca sınıfı | `CLASS_ONLY` | `PC(16:0/18:1)` → `pchol_hs` |
| İkisi de yok | `UNMATCHED` | `PC(P-16:0/18:1)` |

- **Elle yazılan tek tablo, sınıfların kayıtları.** Tek tek lipitlerin kayıtlarını aynı okuyucu, Recon3D adlarından ve sözlükten kendisi çıkarıyor.
- **Okunamayan ad modele gidiyor.** Örnek: oksitlenmiş zincirler. Recon3D kodu, Recon3D adı, tek bir bileşiğin bilinen adı ve kendi kararların yine önce geliyor.
- **Konum yazmıyorsa yaygın olan kabul ediliyor:** `LPC(18:1)` 1-oleoil kaydına gidiyor.
- **Sınıf bağı kesin eşleşme değil.** Ayrı etiketi var ve test sayılarına girmiyor.
- **Birleşik ad da kesin eşleşme değil.** Böyle bir ad, tek sinyal olarak ölçülen birkaç lipidi sayıyor; kayıt yalnızca biri için doğru. Etiketi meslektaş önerdi. Aynı şeyi `;` ile yazan adlar da bu etiketi alıyor (`SM(d16:1/16:0);SM(d18:1/14:0)`). Lipit olmayan birleşik adlara (`mannitol/sorbitol`) dokunulmadı.
- **Adım varsayılan olarak açık**, `--no-lipid-rules` kapatıyor.

Tümör atlasının 2.114 adında, gönderenin Claude eşlemesiyle karşılaştırma:

- O eşlemedeki 637 sınıf bağının 636'sı bizde de aynı kayda gidiyor (25 sınıf kaydı). Kalan ad üç izomer sayıyor ve birinin (d18:1/15:0) Recon3D'de kendi kaydı var; biz o kaydı veriyoruz. Meslektaş bunun doğru olduğunu onayladı.
- Daha önce eşleşmeyen 52 lipit kesin eşleşme aldı. 52'si de o eşlemeyle aynı ve hiçbiri birleşik ad değil. O eşlemeye göre yanlış olan 16 kesin eşleşme de kalktı. Örnek: `2-oleoylglycerophosphoserine` bir kolin lipidine bağlanıyordu.
- 10 ad `ONE_OF_SEVERAL` oldu; 9'unda kayıt o eşlemedekiyle aynı, onuncusu yukarıdaki ad.
- Cevap anahtarındaki 383 adda sonuç değişmedi.

Bu sürümün adı **Plain-to-Recon + lipid rules**. Kuralların sınıf tablosu Claude'un yardımıyla yazıldı ve bu eşlemeye bakılarak düzeltildi; bu yüzden Claude ile karşılaştırma önceki sürümle, yani Plain-to-Recon ile kalıyor. O sürüm 2.114 adda karşılaştırmadaki cevapların aynısını veriyor. Yeni cevaplar ayrı dosyada: `data/external/compare_methods/inputs/plain_to_recon_lipid_rules.csv` (git dışında).

Eski test setleri (v5, 5.543 etiketli ad):

| | Adım kapalı | Adım açık |
|---|---|---|
| Varsayılan mod | 5.128 eşleşme, %97,9 doğru, 110 yanlış | 5.128 eşleşme, %97,9 doğru, 109 yanlış |
| `--review`, AUTO | 4.806 eşleşme, %99,5 doğru, 25 yanlış | 4.815 eşleşme, %99,5 doğru, 25 yanlış |

Yanlış sayıları birer arttı: `octadecenoyl-CoA` adının kayıtlı cevabı eski koddan kalmıştı.

Etiketsiz 7.363 adda eşleşme 1.821'den 1.864'e çıktı, 749 ad da sınıf kaydına bağlandı. Bunların doğruluğu etiketle ölçülemiyor. Kuralları bu adlara ve Claude eşlemesine bakarak düzelttim; yeni bir lipit listesinde uyum daha düşük olabilir. Sınıf bağlarına uzman bakmadı.

### Formül kontrolü, karnitinler ve yağ asitleri (2 Ocak)

Meslektaş bir önceki sürümün cevaplarını inceledi ve cevap anahtarı dışında 34 cevabın başka bir bileşik olduğunu yazdı. Çoğunda model adın bir parçasını atlıyordu. Önerdiği üç şey eklendi:

- **Formül kontrolü** (`plain_to_recon/name_formula.py`): Araç yalnızca adı biliyor, bu yüzden formül adın parçalarından hesaplanıyor: `leucylglutamine` = lösil + glutamin. Seçilen kaydın formülü farklıysa eşleşme verilmiyor. Bilinmeyen bir parça varsa kontrol yapılmıyor. `--no-formula-check` kapatıyor.
- **İzomerler:** `allo-threonine` artık treonine, `2',3'-cyclic` adlar 3',5' kayıtlarına gitmiyor. Formül bunları ayıramıyor.
- **Karnitin ve yağ asidi kuralları** (`lipid_rules.py`): `carnitine(16:0)` → `pmtcrn` (önceden serbest karnitin), `mead acid (20:3n9)` → `M02457`. Etanolamidler de okunuyor.
- **Yalnızca toplam zincir veren adlar** (`SM(d42:0)`) sözlükte olsa bile `CLASS_ONLY`.

Formül hesabı, Recon3D'nin kendi adlarıyla denendi: parçalarından okunabilen 4.824 adın 4.676'sında (%96,9) kayıttaki formülü verdi. Farkların çoğunda eş ad ya da kayıttaki formül hatalı.

| | Önceki sürüm (iki adım kapalı) | Yalnızca lipit adımı | Güncel |
|---|---|---|---|
| 5.543 etiketli ad, varsayılan | 5.128 eşleşme, 110 yanlış | 5.128 eşleşme, 109 yanlış | 5.158 eşleşme, 104 yanlış |
| 5.543 etiketli ad, AUTO | 4.806 eşleşme, 25 yanlış | 4.815 eşleşme, 25 yanlış | 4.875 eşleşme, 30 yanlış |
| Cevap anahtarı (383 ad) | 364 cevap, 355 doğru | 364 cevap, 355 doğru | 367 cevap, 357 doğru |
| Anahtar, çift kayıtlar doğru sayılınca | 362 doğru | 362 doğru | 365 doğru |

- **AUTO'daki 5 yeni yanlış:** Üçünde etiket hatalı görünüyor (`n6 DPA` iki sette, `hexadecenoylcarnitine(9)`), biri çift kayıt (`Caproic acid`), biri belirsiz (`FA C20:1`).
- **Kaybedilen doğru:** 1 ad, `10-Formyl folic acid (10HCOFA)`. Etiket onu tetrahidrofolat kaydına bağlıyor, formülü farklı.
- **Atlasta kalan hatalar:** En az beş cevap hâlâ başka bir bileşik: `pantethine`, `glycocholenate sulfate`, `taurocholenate sulfate`, `androstenediol … monosulfate (3)` ve `cytidine 2' or 3'-monophosphate`.
- **Sınır:** Kurallar bu atlasın hataları görülerek yazıldı. Yeni bir veride etkisi daha küçük olabilir.

Cevaplar: `data/external/compare_methods/inputs/plain_to_recon_lipid_rules_v2.csv` (git dışında). Karşılaştırmadaki önceki sürüm artık `--no-lipid-rules --no-formula-check` ile elde ediliyor; 2.114 adda aynı cevapları veriyor.

### Breast_Cancer_v3 (227 ad)

| Yöntem | Eşleşen | Doğru | Yanlış | Tartışmalı |
|---|---:|---:|---:|---:|
| Eski sürüm, AUTO | 133 | 132 | 0 | 1 |
| **Yeni sözlük, AUTO** | **138** | **137 (%99,3)** | **0** | 1 |
| **Yeni sözlük, REVIEW'suz mod** | **153** | **146 (%95,4)** | **6** | 1 |
| Metabolitics | 152 | 133 (%87,5) | 16 | 3 |

REVIEW'suz mod, Metabolitics ile hemen hemen aynı sayıda ad eşliyor ama 13 fazla doğru ve 10 eksik yanlış veriyor. Tablo v2 sözlükle; v3'te eşleşme sayıları aynı. `--claude-names` ile REVIEW'suz mod bir ad daha eşliyor ve o eşleşme yanlış ("3-Hydroxydodecanedioic acid" → 10 karbonlu 3-hidroksisebasik asit).

### Metabolitics ile aynı setlerde karşılaştırma

Starter notebook'taki ad eşleme adımını aynı adlarla çalıştırdım: önce kendi sözlüğüne bakıyor, bulamazsa RefMet servisine soruyor. Akı analizi ve sınıflandırma kısmı çalıştırılmadı; onlar ad eşlemez.

| Test seti (eşleşen / etiketle uyum) | Metabolitics | Bizim AUTO | Bizim REVIEW'suz mod |
|---|---|---|---|
| MetaboLights (1.800) | %89,6 / %95,1 | %90,4 / **%99,9** | **%95,4** / %98,7 |
| Parkinson (448) | %83,7 / %93,1 | %82,8 / **%99,2** | **%90,6** / %98,3 |
| Besin tabloları (218) | %52,8 / %91,3 | %56,0 / **%96,7** | **%65,6** / %95,1 |
| Human-GEM, zor (803) | %59,9 / %92,5 | %63,1 / **%97,8** | **%77,8** / %92,0 |
| Human-GEM, kolay (1.920) | %80,8 / %97,5 | %98,4 / **%100** | **%99,9** / %99,5 |

- **AUTO** hemen hemen aynı sayıda ad eşliyor ama çok daha az yanılıyor. Üç uzman setinin 1.469 adında (Human-GEM'in yalnızca zor adları) uyumsuz eşleşme 72'ye karşı 18.
- **REVIEW'suz mod** aynı 1.469 adın %75,6'sında doğru cevabı veriyor, Metabolitics %61,2'sinde. Uyumsuz eşleşme sayıları yakın (64 ve 72), ama biz 203 ad fazla eşliyoruz.
- **Metabolitics'in tipik yanlışları** sözlüğündeki hatalı kayıtlardan geliyor: Acetic acid → asetil-glisin, Glycerol → gliserat, Riboflavin → FMN, Ornithine → D-ornitin, Lactic acid → D-laktat.
- **Metabolitics'in önde olduğu yerler:** 77 adda doğru cevabı o verdi, bizim AUTO sustu (REVIEW'suz modda bu sayı 41). 4 adda ise AUTO uyumsuzdu, Metabolitics uyumluydu.
- **Recon3D karşılığı bilinmeyen 6.510 ad:** Metabolitics 588'ine, AUTO 303'üne, REVIEW'suz mod 600'üne eşleşme verdi. Bunların ne kadarının yanlış olduğunu bilmiyoruz.
- **Karşılaştırma tam eşit koşulda değil:** Bizim kurallarımızı bu setlerdeki hataları görerek düzelttik, Metabolitics'i düzeltmedik. Fark gerçekte biraz daha küçük olabilir. Etiketlerin kendisinde de hatalar var ve bunlar iki yöntemin de aleyhine sayılıyor.

### Bu modun bedeli

Yukarıdaki yüzdeler, cevabı Recon3D'de olan adlar için. Recon3D bağlantısı bilinmeyen adlarda durum farklı. Bu modun böyle adlarda (Human-GEM dışındaki beş set) REVIEW'dan eşleşmeye çevirdiği 187 sonuçtan rastgele 50'sini inceledim: **yaklaşık üçte biri yanlıştı.** Örnek: "3-Indolepropionic acid" triptofana gitti. Aynı yerdeki AUTO eşleşmelerinden incelediğim 50 tanede ise açık yanlış görmedim. Bu incelemeyi de bir uzman yapmadı.

**Öneri:** Akı analizi gibi yanlışın pahalı olduğu işlerde `--review` ve yalnızca AUTO; kapsamın önemli olduğu taramalarda REVIEW'suz mod.

---

## 4. Aşama 2'de bizim özgünlüğümüz nerede?

### Cambridge'den hazır aldığımız

Başlangıç modelimiz **SapBERT** (Cambridge Üniversitesi, Language Technology Lab). SapBERT, UMLS tıp sözlüğündeki eş anlamlı adlarla eğitilmiş. Bir adı sayı dizisine çevirir; benzer adların dizileri birbirine yakın olur. Recon3D'yi, metabolit izomerlerini ya da "bu listede doğru cevap yok" demeyi bilmez.

- **Aşama 1'de** SapBERT'i hiç değiştirmeden kullanıyoruz.
- **Aşama 2'de** onu başlangıç noktası olarak alıp kendi verimizle yeniden eğittik.

### Bizim yaptıklarımız

| | SapBERT | Bizim Aşama 2 modelimiz |
|---|---|---|
| Nasıl karşılaştırıyor? | İki adı ayrı ayrı okur, sonra uzaklığa bakar | Yazılan adı ve adayı **birlikte** okur, uyum puanı verir |
| Ne öğrendi? | Genel tıp terimleri | Metabolit adları ve Recon3D kayıtları |
| Nasıl eğitildi? | Eş anlamlı ad çiftleri | Bir doğru, yedi **benzer ama yanlış** aday arasından seçerek |
| Yanlış adaylar | Genel | Aynı formüllü izomerler, adı çok benzeyenler, kısa kısaltmalar |
| "Hiçbiri" diyebilir mi? | Hayır | Evet; ayrı eğittiğimiz kalibratör her ada bir olasılık ve "hiçbiri" payı verir |
| Son kontrol | Yok | Ad gerçekten o metabolitin bilinen adı mı diye sözlükten bakılır |

**Eğitim verisi:** KEGG'deki eş anlamlı adlar (yaklaşık yarısı) ve Recon3D adlarından ürettiğimiz yazım farkları (diğer yarısı). Ayrıntısı bölüm 1'de.

### Dürüst değerlendirme

- Kullandığımız parçalar (adı ve adayı birlikte okuyan model, zor yanlış örnekler, "hiçbiri" seçeneği) makine öğrenmesinde bilinen yöntemler. Yeni bir model mimarisi icat etmedik.
- Özgün olan şunların birleşimi: yalnızca addan yola çıkmak, doğrudan Recon3D'yi hedeflemek, metabolit izomerlerine göre seçilmiş eğitim örnekleri ve **emin değilse bunu söyleyen** karar sistemi.
- Kazancın hepsi modelden gelmiyor. Eski 1.000'lik testte ilk sırada doğru cevap oranı SapBERT'li Aşama 1'de %75,7, eğittiğimiz modelle %79,8, sözlük eklenince %94,2 oldu. O test ayar seçiminde de kullanıldığı için sayılar yalnızca adımları karşılaştırmaya yarar.
- Hocaya tek cümle: *"Cambridge'in genel tıp dili modelini aldık, metabolit adlarıyla yeniden eğitip Recon3D'ye özel, emin olmadığında bunu söyleyen bir eşleştirme sistemine dönüştürdük."*

---

## 5. Sistem ne kadar deterministik?

**Kısa cevap:** Aynı listeyi aynı bilgisayarda tekrar çalıştırınca sonuç bire bir aynı çıkıyor. Liste sırası ya da donanım değişince olasılıklar çok az oynuyor, ama ölçtüğümüz adlarda hiçbir karar değişmedi.

Modelimiz ChatGPT gibi metin üretmiyor, bu yüzden cevapta rastgele seçim yok. Her aday için bir puan hesaplıyor, sonra sabit eşikler ve kurallar uygulanıyor. Eşleştirme sırasında internete de sorulmuyor (modeller yalnızca ilk çalıştırmada iniyor).

### Ölçüm

500 adı (227 meme kanseri, 273 MetaboLights) hem REVIEW'lu hem REVIEW'suz modda karşılaştırdım:

| Ne değişti? | Ad | Değişen karar | Olasılıktaki en büyük fark |
|---|---:|---:|---:|
| Hiçbir şey (programı kapatıp yeniden çalıştırma) | 500 | **0** | **0** |
| Listedeki adların sırası | 500 | **0** | 0,0002 |
| Adları tek tek verme | 500 | **0** | 0,012 |
| GPU yerine CPU | 120 | **0** | 0,006 |

Bu tablo v2 sözlüğüyle ölçüldü. 29 Aralık'ta aynı testi güncel v3 ile (yine 500 ad, CPU için 120) yineledim: hiçbir karar değişmedi, en büyük olasılık farkı 0,013.

"Karar" burada durum (AUTO, REVIEW, MATCHED, UNMATCHED) ve seçilen metabolit demektir. REVIEW nedenleri de aynı kaldı. Yalnızca alternatif adayların listesi birkaç adda değişti (tek tek vermede 5, CPU'da 3).

**Küçük farklar neden oluyor?** Model adları gruplar halinde hesaplıyor. Grup ya da donanım değişince ondalık yuvarlamalar da biraz değişiyor.

**Sözlük değişirse** az sayıda adda öneri değişebilir. 27 Aralık'taki küçük sözlük düzeltmesi, sözlük kaydına dokunulmamış birkaç CoA adında (örneğin "arachidonoyl-CoA") başa baş giden iki adayın sırasını çevirdi. Olasılık orada 0,3'e kadar oynadı; varsayılan sözlükte bu adların hepsi REVIEW'daydı ve öyle kaldı. `--claude-names` ile bir ad ("hexacosenoyl-CoA") REVIEW'dan AUTO'ya geçti ve etiketle uyuşmuyor. Aynı sözlükle tekrar çalıştırınca sonuç yine bire bir aynı.

**Karar hiç mi değişmez?** Garanti değil. Olasılığı bir eşiğin (0,25 / 0,50 / 0,60) hemen yanında olan bir ad diğer tarafa geçebilir. Bu 500 addan 10'u bir eşiğe bu kadar yakındı; hiçbiri geçmedi.

### Sonucu sabit tutan ve değiştirebilen şeyler

| Parça | Durum |
|---|---|
| Model ağırlıkları | Hugging Face'te belirli bir sürüme sabitlendi |
| Kütüphane sürümleri | `requirements.txt` içinde sabit |
| Sözlük (v2) | Hazır dosya. Yeniden kurunca bire bir aynı dosya çıktı |
| Dış kaynaklar (MetaNetX, RefMet, VMH vb.) | Zamanla güncellenir. Yeniden indirilirse sözlük değişebilir; kullandığımız dosyaların tarihi ve özeti `data/external/SOURCES.tsv` içinde |
| Küratör kararları | Bilerek sonucu değiştirir. `--no-curation` ile kapatılır |
| Modeli yeniden eğitmek | Rastgelelik var (veri sırası, eğitim içi rastgele kapatmalar). Tohum 42'ye sabit, ama GPU'da bire bir aynı model garanti değil |

**Ölçmediğimiz:** Modeli farklı tohumlarla yeniden eğitip başarının ne kadar oynadığına bakmadık. Tüm sonuçlar tek bir eğitimden geliyor.

---

## 6. Diğer değişiklikler

- **Hız:** Büyüyen sözlük ad aramasını yavaşlatmıştı. Aramayı yeniden düzenledim: ad başına 39 ms'den 9 ms'ye indi. 204 adda sonuçlar birebir aynı.
- **Git:** Metabolitics deposundan alınan 15 dosya (`test_compare/`, `test_sets/`, `breastcancer_test.csv`) artık takip edilmiyor. Bilgisayarınızda duruyorlar ve değişmediler. Eski commit'lerin geçmişinde hâlâ görünürler.
- **Eski kontroller:** Aday listelerinde etikete uyan öneri oranı %85,7'den %86,3'e çıktı. Nükleotid testi aynı kaldı (%85,6).

## 7. Yeniden üretmek için

```bash
.venv/bin/python scripts/data/fetch_external.py           # ~750 MB, data/external/
.venv/bin/python scripts/data/fix_real_labels.py          # MetaboLights etiketlerinin düzeltilmiş sürümü
.venv/bin/python scripts/data/build_expert_testsets.py    # uzman test setleri
.venv/bin/python scripts/data/build_synonyms_v2.py        # sözlük v2, ~20 sn
.venv/bin/python scripts/data/build_synonyms_v3.py        # sözlük v3 (v2'nin üstüne), ~25 sn
.venv/bin/python scripts/data/build_synonyms_v4.py        # sözlük v4 (v3 + kodlar ve Recon3D adları), birkaç sn
.venv/bin/python scripts/data/build_recon301.py           # 3.01 bileşikleri ve sözlük v5 (Recon3D_301.xml gerekir, betiğin başına bakın), ~20 sn
.venv/bin/python scripts/eval/eval_versions.py run --dict v1 v2 v3 v4 v5 v3_claude   # ölçüm
.venv/bin/python scripts/eval/eval_versions.py report     # tablolar, results/versions.json
.venv/bin/python scripts/eval/check_lipids.py labelled   # lipit adımı ve formül kontrolü açık ve kapalı, ~6 dk (atlas: gönderenin dosyaları gerekir)
.venv/bin/python scripts/eval/compare_metabolitics.py versions   # Metabolitics aynı setlerde (RefMet için internet gerekir)
```

## 8. Sınırlar

- **Kurallar aynı setlere bakılarak düzeltildi** (Metabolon seti yalnızca 31 Aralık'taki lipit kuralında). Sözlük ve REVIEW'suz mod kurallarını, bu setlerdeki hataları gördükten sonra iyileştirdim. Sayılar biraz iyimser olabilir. Metabolon seti bakılmadan ölçüldü, ama adlarının çoğu eski setlerde de geçiyor.
- **Sözlükte olmayan adlar zor.** MetaboLights setlerinde etiketler ChEBI/HMDB numarasından geliyor, sözlük de aynı kaynakları içeriyor. Test adlarını sözlükten silip ölçünce AUTO oranı ilk sette %66,8'e, ikinci sette %44,9'a düşüyor; uyum %99,0 ve %97,4 (ilk etiketlerle ölçüldü).
- **Kalibratör eski sözlükle ayarlandı.** Yeni sözlükle yeniden ayarlanmadı.
- **Lisans:** `recon3d_synonyms_v2.json`, `_v3.json`, `_v4.json` ve `_v5.json` git'e girecek ve depo herkese açık. İçindeki HMDB adlarının ticari kullanımı kısıtlı. Paylaşmadan önce HMDB koşullarını kontrol edin ve kaynakları belirtin; HMDB'nin sitesi otomatik erişimi engellediği için ben doğrulayamadım.
- Breast_Cancer_v3 kararlarını bir uzmanın gözden geçirmesi iyi olur.
