# Metabolitics ad eşlemesi ile plain-to-recon karşılaştırması

## Ne test edildi
Metabolitics starter notebook'undaki `metabolite-name-mapping` adımı, akı analizi ve sınıflandırma olmadan tek başına çalıştırıldı (`scripts/eval/compare_metabolitics.py`). Adım iki parçadan oluşuyor:

1. **Yerel sözlük:** Ad küçük harfe çevrilir ve `new-synonym-mapping.json` içinde birebir aranır.
2. **RefMet:** Bulunamayan adlar RefMet servisine sorulur; dönen standart ad `refmet_recon3d.json` içinde aranır.

## Sonuç 1: Breast_Cancer_v3 (227 ad)
Doğru cevap listesi olmadığı için her eşleşme ad ve Recon3D kaydına bakılarak elle değerlendirildi.

| | Eşleşen | Doğru | Yanlış | Tartışmalı |
|---|---|---|---|---|
| Metabolitics, yerel sözlük | 132 | 124 | 5 | 3 |
| Metabolitics, RefMet adımı | 20 | 9 | 11 | 0 |
| **Metabolitics toplam** | **152** | **133 (%87,5)** | **16** | **3** |
| **plain-to-recon, otomatik onay (AUTO)** | **133** | **132 (%99,2)** | **0** | **1** |
| plain-to-recon, AUTO + REVIEW önerisi | 175 | 149 (%85,1) | 25 | 1 |

plain-to-recon ayrıca 42 adı kontrol için işaretledi (REVIEW): 17'sinde öneri doğru, 25'inde yanlış.

## Sonuç 2: Doğru cevabı bilinen 1.847 ad
Adlar MetaboLights çalışmalarından; doğru cevap, araştırmacının verdiği veritabanı ID'sinden geliyor.

| | Cevap verdiği | Etiketle uyum | Uyuşmayan |
|---|---|---|---|
| Metabolitics, yerel sözlük | 1.398 (%75,7) | %96,4 | 50 |
| Metabolitics, RefMet adımı | 237 (%12,8) | %82,7 | 41 |
| **Metabolitics toplam** | **1.635 (%88,5)** | **%94,4** | **91** |
| **plain-to-recon, AUTO** | **1.538 (%83,3)** | **%99,3** | **10** |
| plain-to-recon, AUTO + REVIEW önerisi | 1.762 (%95,4) | %96,4 | 64 |

Metabolitics daha çok ada cevap veriyor; plain-to-recon'un otomatik cevapları daha az yanılıyor.

## Bulgu: `refmet_recon3d.json` formüle göre eşlenmiş görünüyor
RefMet adımındaki 11 yanlışın hepsinde iki bileşiğin formülü aynı, kendisi farklı: Benzocaine → fenilalanin, Sorbose → inositol, Pseudouridine → üridin, Mannitol → galaktitol, Norleucine → lösin.

Dosyadan rastgele seçilen 200 kaydın 189'unda RefMet formülü vardı; 188'inde formül (hidrojen hariç) eşlenen metabolitinkiyle aynı. 3.525 kayıt yalnızca 1.241 metabolite gidiyor. Bizim ad kontrolümüz kayıtların 641'inde (%18) adın başka bir bileşiğe ait olduğunu söylüyor.

Yerel sözlükteki yanlışlar ayrı türden: Ornithine → D-Ornithine, Glycerol → (S)-Glycerate, Hexadecanoic acid → kolesterol esteri.

**Öneri:** Metabolitics'te `refmet_recon3d.json` yalnızca adı doğrulanan kayıtlarla sınırlanmalı.

## Sınırlar
- plain-to-recon bu 227 ada bakılarak düzeltildi; %99,2 bu yüzden iyimser. Bu düzeltmelerden önceki ilk çalıştırmada 124 AUTO vardı ve biri yanlıştı (Homocysteic acid).
- 1.847 adın büyük kısmı da kuralları geliştirirken kullanıldı; etiketler ve bizim sözlüğümüz aynı kaynağa (ChEBI) dayanıyor.
- 227 adın değerlendirmesini Claude yaptı, bir uzman kontrol etmedi: `compare_metabolitics_breastcancer_judged.csv`.
- `test.csv` aynı veri setinde 2024'te 155 eşleşme gösteriyor, bu çalıştırma 152. Yerel sayı aynı (132). RefMet cevapları o günden beri değişmiş olabilir.
- `test.csv`'deki öteki 15 veri setinin ad listeleri elimizde yok, onlarda ölçüm yapılmadı.

## Tekrar çalıştırma
```bash
.venv/bin/python scripts/eval/compare_metabolitics.py names breastcancer_test.csv
.venv/bin/python scripts/eval/compare_metabolitics.py labels
```
