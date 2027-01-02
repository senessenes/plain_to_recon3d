# Deneme: KEGG adları olmadan eğitilen model

Soru: Eğitim verisinden KEGG adlarını çıkarırsak araç ne kadar kötüleşir?

**Kısa cevap:** Araç bütün olarak kötüleşmedi. Tek görünen kayıp, sözlük tamamen kapalıyken KEGG adlarından oluşan testte yaklaşık 2 puan.

Kullandığımız model (`models/ce_listwise_v2`) değişmedi. Buradaki her şey bu klasördedir.

## Ne yapıldı

- Eğitim grupları 12.213'ten 5.991'e indi: `kegg_external_sem` ve `kegg_syn` kaynaklı olanlar çıkarıldı. Kalanların adayları yalnızca Recon3D adlarıdır.
- Ayarlar eskisiyle aynı. Eğitimdeki şansın etkisini görmek için her veri üç farklı başlangıçla (42, 43, 44) denendi.
- "Kullandığımız model", KEGG'li verinin 42 ile eğitilmiş halidir. KEGG'li satırlarda kalibratörü bugünkü kodla yeniden ayarlandı.

## Sonuç

Bütün araç, sekiz set, etiketli 5.543 ad, varsayılan mod:

| Model | Eşleşen | Doğru | Yanlış |
|---|---|---|---|
| Kullandığımız model | 5.130 | %97,9 | 109 |
| KEGG'li, üç eğitim | 5.138 / 5.142 / 5.143 | %97,8 / 97,5 / 97,7 | 114 / 127 / 116 |
| KEGG'siz, üç eğitim | 5.133 / 5.134 / 5.126 | %97,7 / 97,8 / 97,8 | 117 / 111 / 115 |

Daha zor durumlar, ilk tercihin doğruluğu:

| Test | KEGG'li, üç eğitim | KEGG'siz, üç eğitim |
|---|---|---|
| Aynı 5.543 ad, her ad önce sözlükten silinmiş | %87,6 / 87,5 / 88,1 | %86,9 / 87,2 / 87,7 |
| `eval_queries.csv` test bölümü (çoğu KEGG adı), sözlük kapalı | %79,3 / 78,8 / 80,5 | %77,7 / 77,2 / 77,2 |

## Sınırlar

- Kalibratör (olasılıkları ayarlayan birkaç sayı) hâlâ `eval_queries.csv` ile ayarlanıyor; oradaki adların yaklaşık dörtte üçü KEGG'den. İçinde ad yok, ama tamamen KEGG'siz bir sürüm için bu da değişmeli.
- Model yayımlanacaksa test sonucuna göre en iyi başlangıç seçilmemeli. `no_kegg_s42`, eski modelle aynı başlangıcı kullanır.

## Yeniden çalıştırma

```bash
.venv/bin/python experiments/no_kegg/make_train_data.py
experiments/no_kegg/train_all.sh
experiments/no_kegg/fit_all.sh with_kegg_s42 with_kegg_s43 with_kegg_s44 no_kegg_s42 no_kegg_s43 no_kegg_s44
for i in 0 1 2 3; do .venv/bin/python experiments/no_kegg/measure.py tool $i & done; wait
.venv/bin/python experiments/no_kegg/measure.py report
.venv/bin/python experiments/no_kegg/measure.py unknown
```
