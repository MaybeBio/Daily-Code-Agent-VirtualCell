# Web Arayüzü — Tek Hücre RNA Temsil Karşılaştırma

Bu arayüz, projede elle yapılan iş akışını (`work/` altındaki betikler) tek bir web sayfasından çalıştırılabilir hale getirir. Akış şöyledir:

1. Veri yüklenir.
2. Ön hazırlık otomatik yapılır.
3. Yöntemler seçilip karşılaştırılır.
4. Sonuçlar tablo ve grafik olarak alınır.

Hesaplamalar projenin kendi kodu ile yapılır:
- `evaluate_benchmark.py`
- `run_novel_analyses.py`
- `analyze_bio_and_costs.py`
- `prepare_tissue_benchmarks.py`
- `run_*_local.py`

Bu yüzden sonuçlar rapordaki sayılarla aynıdır. Örneğin PBMC'de scFoundation kNN-5 Makro F1 0,9395, Geneformer SVM-RBF 0,9418 çıkar.

## Kurulum ve çalıştırma

```bash
pip install -r webapp/requirements.txt
python webapp/run.py            # http://127.0.0.1:8000 açılır
python webapp/run.py --port 8080 --no-browser
```

## Sekmeler

| # | Sekme | Ne yapar | Projedeki karşılığı |
|---|---|---|---|
| 1 | Veri Yükleme | `.h5ad` dosyasını sürükle-bırak ile yükler ve meta veriyi inceler. Hücre tipi, batch ve koşul sütunlarını otomatik önerir. Ham sayım matrisini (`X`, `layers['counts']` veya `raw.X`) bulur. Projedeki 3 hazır doku (PBMC, Pankreas, Akciğer) tek tıkla eklenebilir. | `make_kang_benchmark_2000.py`, `prepare_tissue_benchmarks.py` |
| 2 | Ön Hazırlık | Adımları canlı izler. QC grafiklerini, hazır temsilleri ve foundation model durumunu gösterir. Embedding yüklemeye izin verir. | aynı + `run_*_local.py` |
| 3 | Sınıflandırma | Leave-One-Group-Out ile 4 sınıflandırıcı (kNN-5, LogReg, SVM-RBF, MLP) çalıştırır. Makro F1 tablosu, batch bazında skorlar, sınıf bazında F1 ve karışıklık matrisi verir. | `evaluate_benchmark.py` |
| 4 | Kümeleme & Entegrasyon | Hesaplanan ölçütler: ARI, NMI, ASW, AvgBIO, AvgBatch, iLISI, scIB ve saflık ölçütleri. Ayrıca biyoloji–entegrasyon dengesi grafiği çizer. | `evaluate_benchmark.py` |
| 5 | Görselleştirme | İki temsili yan yana t-SNE veya PCA ile gösterir. Renklendirme hücre tipi, batch veya koşula göre seçilebilir. | yeni |
| 6 | Temsil Füzyonu | Concat + LogReg ve öğrenilebilir ağırlıklı füzyon yapar; öğrenilen ağırlıkları gösterir. | `run_novel_analyses.py` |
| 7 | Az Veri Testi | Eğitim verisinin %5–%100'ü ile, çok tohumlu, öğrenme eğrisi çizer. | `run_novel_analyses.py` |
| 8 | Koşul Geçişi | İstenen iki koşul arasında (ör. ctrl ↔ stim) eğitim/test yapar. | `run_novel_analyses.py` (genelleştirildi) |
| 9 | Hata Analizi | En sık karışan sınıf çiftlerini bulur ve marker gen gradyanını gösterir. | `analyze_bio_and_costs.py` |
| 10 | Genel Özet & Geçmiş | Son sonuçları tek tabloda birleştirir, otomatik bulgular çıkarır ve tüm geçmişi listeler. | yeni |

Her tablo CSV olarak, her sonuç JSON olarak indirilebilir.

## Otomatik ön hazırlık adımları

1. **Ham sayım tespiti.** Negatif olmayan tam sayı içeren matris aranır: `X`, sonra `layers['counts']`, sonra `raw.X`.
2. **Gen kimlikleri.**
   - scGPT, scFoundation ve scBERT gen sembolü ister. Geneformer ise Ensembl kimliği ister.
   - Gen adları Ensembl ise semboller `var` sütunlarından (`feature_name`, `gene_symbols` …) alınır.
   - Gen adları sembol ise Ensembl kimliği `var['ensembl_id']` sütunundan alınır. Bu sütun yoksa `data/hgnc_complete_set.txt` (HGNC) ile eşlenir.
   - Yinelenen semboller, en yüksek toplam sayımlı kopya tutularak tekilleştirilir.
3. **Meta veri.** `cell_type`, `batch` ve `condition` sütunları standart hale getirilir. Az örnekli sınıflar çıkarılır.
4. **Tabakalı alt örnekleme.** Batch × hücre tipi oranları korunur (en büyük kalan yöntemi, projedeki ile aynı). Varsayılan 2.000 hücredir.
5. **Normalizasyon ve QC.** log1p(CP10K) uygulanır ve HVG seçilir. Sayım dağılımı ile batch × tip tablosu hazırlanır.
6. **Taban temsiller.** Log1p + SVD, HVG + PCA, Autoencoder (CPU veya GPU) ve Harmony üretilir.
7. **Foundation modeller.** Model ağırlıkları ve GPU varsa `work/run_*_local.py` betikleri hazırlanan veri üzerinde çalıştırılır. Hazır örnek dokularda projede hesaplanmış embedding'ler otomatik bağlanır.

## Foundation modeller hakkında

Model ağırlıkları boyutları nedeniyle repoda yok (`.gitignore`). Bu bilgisayarda çalıştırmak için şu dosyalar `work/` altına konmalıdır:

- `scGPT_human/`, `scGPT_source/`
- `geneformer_v2_104m/`
- `scFoundation_source/`
- `scBERT_assets/`, `scBERT_source/`

Bunlara ek olarak CUDA'lı PyTorch gerekir. Arayüz eksik dosyaları her model kartında listeler.

Model çalıştırılamıyorsa embedding başka bir ortamda (ör. Colab) üretilip **Ön Hazırlık → Foundation modeller → Hazır embedding dosyası yükle** ile eklenebilir:

1. Ön Hazırlık sayfasından hazırlanmış veriyi (`prepared.h5ad`) indirin.
2. Modeli bu veri üzerinde çalıştırın.
3. Çıktıyı yükleyin. Hücreler kimliklerine göre eşleştirilir.

Desteklenen biçimler:
- `.h5ad`: hücreler `obs_names` ile eşleşir.
- `.csv` / `.tsv`: ilk sütun hücre kimliğidir.
- `.npy`: satırlar hazırlanan hücre sırasında olmalıdır.

Aynı yolla başka herhangi bir yöntemin temsili de karşılaştırmaya eklenebilir.

## Klasör yapısı

```
webapp/
  run.py                 # sunucuyu başlatır
  backend/
    server.py            # FastAPI uç noktaları
    pipeline.py          # otomatik ön hazırlık
    analyses.py          # analizler (work/ altındaki kodu çağırır)
    models.py            # foundation model kontrolü ve çalıştırma
    datasets.py          # veri seti / temsil / sonuç kayıtları
    jobs.py              # arka plan iş kuyruğu (ilerleme + günlük)
  static/                # ön yüz (saf JavaScript + Chart.js)
  storage/               # yüklenen veriler, temsiller ve sonuçlar (git'e eklenmez)
```

## Notlar

- Ağır işler arka planda tek kuyrukta çalışır. Üst çubukta ilerleme görünür ve işler iptal edilebilir.
- GPU yoksa Autoencoder CPU'da eğitilir. 2.000 hücrelik veride tüm temsillerle sınıflandırma birkaç dakika sürer.
- Harmony batch etiketini kullanarak tüm veriye uydurulduğu için yalnızca etiketsiz (kümeleme/entegrasyon) analizlerde seçilebilir.
