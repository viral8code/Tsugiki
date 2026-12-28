# Tsugiki

**Tsugiki** はウイルス向けの de novo ゲノムアセンブラです。Illumina のショートリードか、Nanopore の長いリードを渡すと、参照ゲノムなしでウイルスのゲノムを組み立てます。

- 単離したウイルスと、タイル状のアンプリコン (ARTIC など) を組み立てられます
- 環状か線状か、混入の疑いがあるか、少数派の違いがあるかを、配列の見出しに書きます
- k やカットオフなどの設定はリードから自動で決めます

> [!CAUTION]
> Tsugiki は開発中の実験的なソフトウェアです。見出しの項目や組み上がる配列は、バージョンによって変わります。
> 結果を解析に使う場合は、近縁のゲノムと比べるなどして正しさを確認してください。

## 動作環境

- Windows (x64)
- Linux (x64)：Ubuntu 24.04 で動作を確認しています。Releases で配っている実行ファイルは glibc 2.34 以上が必要です (Ubuntu 22.04 以降など)
- Linux (arm64) / macOS：Releases で実行ファイルを配っていますが、動作は確認していません

試した公開データの多くは、4 スレッドで数分以内、メモリ 4 GB 以下で組めました。宿主のリードが多い試料では、17 分・5.1 GB かかったものもあります。

## インストール

### 実行ファイルを使う

1. [Releases](https://github.com/viral8code/Tsugiki/releases/latest) から、OS に合うファイルをダウンロードします (Windows は `win-x64.zip`、Linux は `linux-x64.tar.gz` で終わるもの)
2. 展開します。中身は実行ファイル 1 つで、.NET のインストールは要りません
3. 展開したフォルダで、次のコマンドを実行します。ヘルプが表示されれば準備完了です

Windows (PowerShell):

```powershell
.\Tsugiki.exe -h
```

Linux / macOS:

```bash
./Tsugiki -h
```

### ソースからビルドする

[.NET 11 SDK](https://dotnet.microsoft.com/download) が必要です。

```bash
git clone https://github.com/viral8code/Tsugiki.git
```

```bash
cd Tsugiki
```

```bash
dotnet publish Tsugiki.csproj -c Release -p:PublishAot=false -o publish
```

`publish` フォルダに実行ファイルができます。次のコマンドでヘルプが表示されれば準備完了です。

```powershell
.\publish\Tsugiki.exe -h
```

.NET なしで動く実行ファイルを作るには、`-p:PublishAot=false` の代わりに `-r win-x64` か `-r linux-x64` を付けます。この場合は C++ のツールチェーンも要ります (Windows は Visual Studio の「C++ によるデスクトップ開発」、Ubuntu は `clang` と `zlib1g-dev`)。

## 使い方

このあとの例は Windows の書き方で、`Tsugiki.exe` のあるフォルダで実行します。Linux と macOS では `.\Tsugiki.exe` を `./Tsugiki` に読み替えてください。

ペアエンドのショートリード:

```powershell
.\Tsugiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -t out
```

シングルエンド:

```powershell
.\Tsugiki.exe -1 reads.fastq.gz -t out
```

断片化してから読んだアンプリコン (COVIDSeq、Nextera など):

```powershell
.\Tsugiki.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -amp on -t out
```

Nanopore (R10.4.1):

```powershell
.\Tsugiki.exe -ont reads.fastq.gz -t out
```

Nanopore で読んだアンプリコン:

```powershell
.\Tsugiki.exe -ont reads.fastq.gz -primers primer.bed -t out
```

`-t` は出力先です。同じ名前のディレクトリがすでにあると、実行を中止します。

## 結果の見方

始めに設定の一覧、終わりに結果のまとめが画面に出ます。

```text
[Report] 配列: 1 本 (合計 111,624 bp、最長 111,624 bp)
[Report] 形: 環状 0 本、線状 0 本、環状か線状かを決められないもの 1 本
[Report] 書き出し先: out/unitigs.fasta (詳しい記録は Tsugiki.log)
[Report] かかった時間: 25 秒
```

組み上がった配列は `out/unitigs.fasta` にあります。注釈や品質評価には、少数派の配列などを除いた `out/main.fasta` を使ってください。配列ごとに、次のような見出しが付きます。

```text
>1 length=5386 circular=true relative_depth=1.00 component=1 variants=1
```

まず次の点を見てください。

- `length`: 近縁のウイルスのゲノムの長さに近いか
- `circular=true` / `topology=linear`: ゲノムの形。`topology=unresolved` は環状か線状かを決められなかったもの、`topology=unknown` は環に閉じず形が分からないもの
- `relative_depth`: 本体を 1 としたときの深さ
- `contamination=suspected`: 宿主などの混入の疑いがある配列
- `variant=minor`: 少数派の配列。多数側の配列とは別に書き出している

ほかの項目は [出力](docs/outputs.md) にあります。

## 詳しい説明

- [オプション](docs/options.md)：全オプションと既定値
- [出力](docs/outputs.md)：出力ファイルと、見出しの全項目
- [ベンチマーク](docs/benchmark.md)：公開データでの結果と、時間・メモリ
- [Nanopore の長いリード](docs/nanopore.md)：組み立て方、Illumina との併用、アンプリコン、いまの限り
- [短いリードの組み立て](docs/short-reads.md)：処理の中身

## ライセンス

[MIT](LICENSE.txt)
