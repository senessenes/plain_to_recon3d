# Son test sonuçları (29 Aralık 2026)

> **2 Ocak 2027:** Varsayılan artık Recon3D 3.01'i de kapsıyor (sözlük v5). Aşağıdaki tablo BiGG listesiyle ölçüldü (`--recon bigg`). Yeni varsayılanla toplam satırı: REVIEW'suz 5.128 (%92,5) · doğru %97,9 · yanlış 110; `--review` ile AUTO 4.806 (%86,7) · doğru %99,5 · yanlış 25. Etiketi olmayan 7.363 adda eşleşme 663'ten 1.821'e çıktı; artışın çoğu, etiketi yalnızca 3.01'de olan Human-GEM adları. Ayrıntı: `yenilikler.md`, bölüm 2.
>
> Aynı gün modelden önce çalışan lipit adımı eklendi: REVIEW'suz 5.128 (%92,5) · doğru %97,9 · yanlış 109; `--review` ile AUTO 4.815 (%86,9) · doğru %99,5 · yanlış 25. Sınıf bağları (`CLASS_ONLY`) ve birleşik adlar (`ONE_OF_SEVERAL`) bu sayılarda yok. Ayrıntı: `yenilikler.md`, bölüm 3.
>
> Son olarak formül kontrolü ile karnitin ve yağ asidi kuralları eklendi (güncel varsayılan): REVIEW'suz 5.158 (%93,1) · doğru %98,0 · yanlış 104; `--review` ile AUTO 4.875 (%87,9) · doğru %99,4 · yanlış 30.

BiGG listesinin sözlüğü (v4, Claude'un adları olmadan) ve düzeltilmiş MetaboLights etiketleriyle. v4, v3'e her metabolitin Recon3D kodunu ve adını ekler; v3'e göre yalnızca iki Human-GEM satırı ve toplam değişti (Recon3D koduyla yazılmış 4 ad). 31 Aralık'ta genel lipit kaydı kuralı eklendi; yalnızca Metabolon satırının REVIEW'suz sütunu, toplam ve etiketsiz ad sayısı değişti.

| Test seti (ad sayısı) | Doğru cevapları (ground truth) kim hazırladı? | REVIEW var (`--review`, AUTO eşleşmeler) | REVIEW yok (29 Aralık'tan beri varsayılan) | Metabolitics |
|---|---|---|---|---|
| MetaboLights (1.800) | Veriyi yükleyen araştırmacılar (yazdıkları ChEBI/HMDB numarası, Recon3D'ye numarayla bağlandı); 72 etiketi Claude düzeltti | 1.628 (%90,4) · doğru %99,9 · yanlış 1 · REVIEW 133 | 1.717 (%95,4) · doğru %98,7 · yanlış 22 | 1.613 (%89,6) · doğru %95,1 · yanlış 79 |
| Parkinson çalışmaları (448) | Recon3D'yi geliştiren araştırma grubu (Thiele / Fleming) | 371 (%82,8) · doğru %99,2 · yanlış 3 · REVIEW 54 | 406 (%90,6) · doğru %98,3 · yanlış 7 | 375 (%83,7) · doğru %93,1 · yanlış 26 |
| Besin tabloları (218) | Aynı grup (Thiele / Fleming); adlar USDA ve Frida besin tablolarından | 122 (%56,0) · doğru %96,7 · yanlış 4 · REVIEW 34 | 143 (%65,6) · doğru %95,1 · yanlış 7 | 115 (%52,8) · doğru %91,3 · yanlış 10 |
| Human-GEM, zor adlar (803) | Human-GEM ekibi (SysBioChalmers) | 510 (%63,5) · doğru %97,8 · yanlış 11 · REVIEW 203 | 626 (%78,0) · doğru %92,0 · yanlış 50 | 481 (%59,9) · doğru %92,5 · yanlış 36 |
| Human-GEM, kolay adlar (1.920) | Human-GEM ekibi (SysBioChalmers) | 1.890 (%98,4) · doğru %100,0 · yanlış 0 · REVIEW 30 | 1.920 (%100) · doğru %99,5 · yanlış 10 | 1.551 (%80,8) · doğru %97,5 · yanlış 39 |
| Metabolon (354) | Recon3D'yi geliştiren araştırma grubu (Thiele); adlar Metabolon laboratuvar kataloğundan | 283 (%79,9) · doğru %99,3 · yanlış 2 · REVIEW 56 | 312 (%88,1) · doğru %97,4 · yanlış 8 | 286 (%80,8) · doğru %93,0 · yanlış 20 |
| **Etiketli setler toplam** (5.543) | – | 4.804 (%86,7) · doğru %99,6 · yanlış 21 · REVIEW 510 | 5.124 (%92,4) · doğru %98,0 · yanlış 104 | 4.421 (%79,8) · doğru %95,2 · yanlış 210 |
| Meme kanseri listesi (227)* | Uzman etiketi yok; cevapları Claude değerlendirdi | 138 (%60,8) · doğru %99,3 · yanlış 0 · REVIEW 41 | 153 (%67,4) · doğru %95,4 · yanlış 6 | 152 (%67,0) · doğru %87,5 · yanlış 16 |

**Hücreler nasıl okunur?** Eşleşen ad sayısı (setteki payı) · eşleşenlerin ne kadarı etiketle uyumlu · uyumsuz eşleşme sayısı. "REVIEW" sayısı, sistemin öneri verip insan onayına bıraktığı adlardır; eşleşmeye sayılmaz.

- *Meme kanseri listesinin uzman etiketi yok, cevapları Claude değerlendirdi. Tartışmalı eşleşmeler (bizde 1, Metabolitics'te 3) doğru ya da yanlış sayılmadı. Listede Recon3D'de bulunmayan adlar da var, bu yüzden %100 eşleşme beklenmez. Toplama dahil değil.
- Setler kısmen aynı adları içeriyor. Toplamın üçte birinden fazlası Human-GEM'in kolay adları; toplam satırı tek başına başarı ölçüsü değildir.
- Etiketi olmayan 7.363 adda REVIEW'lu mod 329, REVIEW'suz mod 663, Metabolitics 681 eşleşme verdi. Bunların doğruluğu bu tabloda ölçülmedi.
- Kurallarımız bu setlerin hatalarına bakılarak geliştirildi (Metabolon setindeki lipit adları için de 31 Aralık'ta bir kural eklendi); Metabolitics için böyle bir ayar yapılmadı.
- Metabolitics'in RefMet cevapları `results/refmet_answers.json` içinde saklı olanlardır, servise yeniden sorulmadı.

Yeniden üretmek için: `scripts/eval/eval_versions.py run --dict v4`, ardından `report` ve `scripts/eval/compare_metabolitics.py versions`.
