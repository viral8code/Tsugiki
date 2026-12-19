# Tsugiki

**Tsugiki** はウイルス向けのショートリード (シングルエンド / ペアエンド) の de novo ゲノムアセンブラです。
[Tsumiki](https://github.com/viral8code/Tsumiki) (細菌の単離株)・[Kibako](https://github.com/viral8code/Kibako) (メタゲノム) に続く 3 作目です。

> [!CAUTION]
> Tsugiki は開発を始めたばかりの段階です。いまは信頼できる k-mer から分岐のない unitig を組み、FASTA に書き出すところまでです。

最初の対象は、単離したウイルス 1 種の Illumina ペアエンド (150bp 前後) です。

## 土台

いまのコードは Tsumiki (viral ブランチ) のうち、生物種に依らない部分を移したものです。

- リードの読み込み (FASTQ / gzip、Phred オフセットとリード長の推定)
- k-mer の数え上げ (メモリ予算つき、1 回しか出ない k-mer の門、ディスクかメモリに置く中間データ)
- k-mer スペクトルからのカットオフと k の自動選択
- 分岐のない unitig の組み上げ (分岐のない閉路も含む)
- FASTA の書き出し、ログ (日本語・英語・中国語)

## ビルド

[.NET 10 SDK](https://dotnet.microsoft.com/download) が必要です。

```bash
dotnet build Tsugiki.csproj -c Release
```

```bash
dotnet test Tsugiki.Tests/Tsugiki.Tests.csproj -c Release
```

## 使い方

```bash
Tsugiki -1 reads_1.fq.gz -2 reads_2.fq.gz -t out
```

`out/unitigs.fasta` に unitig を書き出します。オプションの一覧は `-h` で表示します。

## ライセンス

[MIT](LICENSE.txt)
