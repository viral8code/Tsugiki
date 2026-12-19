# Tsugiki

**Tsugiki** はウイルス向けのショートリード (シングルエンド / ペアエンド) の de novo ゲノムアセンブラです。
[Tsumiki](https://github.com/viral8code/Tsumiki) (細菌の単離株)・[Kibako](https://github.com/viral8code/Kibako) (メタゲノム) に続く 3 作目です。

> [!CAUTION]
> Tsugiki は開発を始めたばかりの段階です。いまは信頼できる k-mer から分岐のない unitig を組み、環に閉じるものの形を決めて FASTA に書き出すところまでです。

最初の対象は、単離したウイルス 1 種の Illumina ペアエンド (150bp 前後) です。

## 土台

いまのコードは Tsumiki (viral ブランチ) のうち、生物種に依らない部分を移したものです。

- リードの読み込み (FASTQ / gzip、Phred オフセットとリード長の推定)
- k-mer の数え上げ (メモリ予算つき、1 回しか出ない k-mer の門、ディスクかメモリに置く中間データ)
- k-mer スペクトルからのカットオフと k の自動選択
- 分岐のない unitig の組み上げ (分岐のない閉路も含む)
- FASTA の書き出し、ログ (日本語・英語・中国語)

## ウイルス向けに足したもの

- **深さの間引き (`-nd`)**: k-mer の深さが目標 (既定 100) の 2 倍を超えるとき、リードごとの深さに合わせて間引いてから数え直します。浅い領域のリードは全部残し、深い領域だけを目標の深さまで減らします。深さが数千倍を超えると、誤りの k-mer も数十回出て本物と見分けにくくなるためです。
- **誤りのほとんどないデータのカットオフ**: 1 回しか出ない k-mer が推定ゲノムサイズの 5% 未満なら、切り分ける誤りがないとみなしてカットオフを 2 にします。
- **環の形の判定**: 環に閉じる unitig は、リードの始まり (5' 端) が決まった位置に積み上がるかで形を決めます。
  - 積み上がりがない (または片方の鎖だけ): 環状。1 周ぶんを `circular=true` で書きます。
  - 順鎖と逆鎖がある区間の両端に積み上がる: 末端反復 (DTR) を持つ線状のゲノムが環に見えているので、反復を両端に持つ線状として `topology=linear terminal_repeat=<長さ>` で書きます。
  - 一点の両側に積み上がる: そこで切った線状として `topology=linear` で書きます。

見出しの形は `>番号 length=長さ [circular=true | topology=...]` です。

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
