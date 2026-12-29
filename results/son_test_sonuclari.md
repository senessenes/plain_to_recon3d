# Son test sonuçları (27 Aralık 2026)

Varsayılan sözlük (v3, Claude'un adları olmadan) ve düzeltilmiş MetaboLights etiketleriyle.

| Test seti (ad sayısı) | Doğru cevapları (ground truth) kim hazırladı? | REVIEW var (`--review`, AUTO eşleşmeler) | REVIEW yok (29 Aralık'tan beri varsayılan) | Metabolitics |
|---|---|---|---|---|
| MetaboLights (1.800) | Veriyi yükleyen araştırmacılar (yazdıkları ChEBI/HMDB numarası, Recon3D'ye numarayla bağlandı); 72 etiketi Claude düzeltti | 1.628 (%90,4) · doğru %99,9 · yanlış 1 · REVIEW 133 | 1.717 (%95,4) · doğru %98,7 · yanlış 22 | 1.613 (%89,6) · doğru %95,1 · yanlış 79 |
| Parkinson çalışmaları (448) | Recon3D'yi geliştiren araştırma grubu (Thiele / Fleming) | 371 (%82,8) · doğru %99,2 · yanlış 3 · REVIEW 54 | 406 (%90,6) · doğru %98,3 · yanlış 7 | 375 (%83,7) · doğru %93,1 · yanlış 26 |
| Besin tabloları (218) | Aynı grup (Thiele / Fleming); adlar USDA ve Frida besin tablolarından | 122 (%56,0) · doğru %96,7 · yanlış 4 · REVIEW 34 | 143 (%65,6) · doğru %95,1 · yanlış 7 | 115 (%52,8) · doğru %91,3 · yanlış 10 |
| Human-GEM, zor adlar (803) | Human-GEM ekibi (SysBioChalmers) | 507 (%63,1) · doğru %97,8 · yanlış 11 · REVIEW 206 | 625 (%77,8) · doğru %92,0 · yanlış 50 | 481 (%59,9) · doğru %92,5 · yanlış 36 |
| Human-GEM, kolay adlar (1.920) | Human-GEM ekibi (SysBioChalmers) | 1.890 (%98,4) · doğru %100,0 · yanlış 0 · REVIEW 30 | 1.919 (%99,9) · doğru %99,5 · yanlış 10 | 1.551 (%80,8) · doğru %97,5 · yanlış 39 |
| Metabolon (354) | Recon3D'yi geliştiren araştırma grubu (Thiele); adlar Metabolon laboratuvar kataloğundan | 283 (%79,9) · doğru %99,3 · yanlış 2 · REVIEW 56 | 313 (%88,4) · doğru %96,5 · yanlış 11 | 286 (%80,8) · doğru %93,0 · yanlış 20 |
| **Etiketli setler toplam** (5.543) | – | 4.801 (%86,6) · doğru %99,6 · yanlış 21 · REVIEW 513 | 5.123 (%92,4) · doğru %97,9 · yanlış 107 | 4.421 (%79,8) · doğru %95,2 · yanlış 210 |
| Meme kanseri listesi (227)* | Uzman etiketi yok; cevapları Claude değerlendirdi | 138 (%60,8) · doğru %99,3 · yanlış 0 · REVIEW 41 | 153 (%67,4) · doğru %95,4 · yanlış 6 | 152 (%67,0) · doğru %87,5 · yanlış 16 |

**Hücreler nasıl okunur?** Eşleşen ad sayısı (setteki payı) · eşleşenlerin ne kadarı etiketle uyumlu · uyumsuz eşleşme sayısı. "REVIEW" sayısı, sistemin öneri verip insan onayına bıraktığı adlardır; eşleşmeye sayılmaz.

- *Meme kanseri listesinin uzman etiketi yok, cevapları Claude değerlendirdi. Tartışmalı eşleşmeler (bizde 1, Metabolitics'te 3) doğru ya da yanlış sayılmadı. Listede Recon3D'de bulunmayan adlar da var, bu yüzden %100 eşleşme beklenmez. Toplama dahil değil.
- Setler kısmen aynı adları içeriyor. Toplamın üçte birinden fazlası Human-GEM'in kolay adları; toplam satırı tek başına başarı ölçüsü değildir.
- Etiketi olmayan 7.363 adda REVIEW'lu mod 329, REVIEW'suz mod 694, Metabolitics 681 eşleşme verdi. Bunların doğruluğu bu tabloda ölçülmedi.
- Kurallarımız, Metabolon dışındaki setlerin hatalarına bakılarak geliştirildi; Metabolitics için böyle bir ayar yapılmadı.
- Metabolitics'in RefMet cevapları `results/refmet_answers.json` içinde saklı olanlardır, servise yeniden sorulmadı.

Yeniden üretmek için: `scripts/eval/eval_versions.py run --dict v3`, ardından `report` ve `scripts/eval/compare_metabolitics.py versions`.
