# 出力

`-t` で指定したディレクトリに書き出すファイルと、FASTA の見出しの読み方です。

## ファイル

| ファイル | 内容 |
|---|---|
| `unitigs.fasta` | 組み上がった配列のすべて |
| `main.fasta` | `unitigs.fasta` から、少数派の配列 (`variant=minor`) と、使われなかったリードを組み直した配列 (`leftover=true`) を除いたもの |
| `Tsugiki.log` | 実行の記録。自動で決めた k やカットオフ、警告、段ごとの時間が残る |

ほかのファイルとフォルダは途中のデータです。消してもかまいません。初めから残さないときは `-rt` を付けます。

配列は、組み上がった配列、少数派の配列 (`variant=minor`)、使われなかったリードを組み直した配列 (`leftover=true`) の順に並びます。

注釈や品質評価には `main.fasta` を渡してください。少数派の配列は本体の一部を言い直した短い配列なので、`unitigs.fasta` をそのまま渡すと、別のゲノムとして数えられることがあります。番号と見出しは 2 つのファイルで同じです。混入の疑いがある配列 (`contamination=suspected`) は、本物の分節に印が付くことがあるため、`main.fasta` にも残しています。`-vm cut` で切った所の枝 (`variant=branch`) も、両方が入ります。

## 見出しの例

```text
>1 length=5386 circular=true relative_depth=1.00 component=1 variants=1
```

先頭の数字は配列の番号、`length` は塩基数です。あとの項目は当てはまるときだけ付きます。

## 形

| 項目 | 意味 |
|---|---|
| `circular=true` | 環状。1 周ぶんを書いている |
| `topology=linear` | 線状で、両端を決められた |
| `terminal_repeat=長さ` | 線状で、両端に同じ配列 (末端反復) がある。両端に 1 つずつ書いている |
| `terminal_repeat_source=depth ends=approximate` | 末端反復を深さから決めた。端の位置はおよそ |
| `topology=unresolved` | 環に閉じたが、環状か線状かを決められない。末端反復があれば、1 つ分に縮んでいる |
| `topology=unknown` | 形を決められない。環に閉じず、両端も決まらなかった |

`topology=unknown` の配列は、途中で切れた断片のこともあれば、端まで組めていて、それを確かめる手がかりがないこともあります。少数派の配列には、形の印を付けません。Nextera のように分子の端が残らないライブラリでは、本当に環状でも `topology=unresolved` になることがあります。

## 深さと混入

| 項目 | 意味 |
|---|---|
| `relative_depth=数` | 本体を 1 としたときの深さ |
| `component=番号` | 端の重なりで繋がる配列のまとまり。本体は 1 |
| `main_group=yes` | 本体のまとまり。分節のあるウイルスでは、深さの近い別のまとまりにも付く |
| `contamination=suspected` | 本体と繋がらず、ずっと浅い。宿主やベクターの疑いがある。配列は捨てていない |
| `leftover=true` | 使われなかったリードを、小さい k で組み直した配列 |

## 繋いだ所

| 項目 | 意味 |
|---|---|
| `filled=数` | 深さが足りずに切れた所を、浅い k-mer で埋めた数 |
| `shallow=数` | 浅い所だけを別に組んで足した配列の数 |
| `spanned=数` | 切れ目をまたぐリードで繋いだ数 |
| `paired=数` | リード対で繋いだ数 |
| `suspect_joins=位置,…` | 繋いだ所のうち、リード対の数や距離が周りと合わない位置 (1 から数える)。配列は変えていない |

`suspect_joins` がないことは、繋ぎ方が正しいことの証明にはなりません。小さなずれは見つけられないことがあります。

## 順番だけ分かる隣の配列

間の塩基を決められずに切れていても、リード対から次の配列が分かることがあります。その場合は配列を繋がず、見出しに隣の番号を書きます。短いリードの対を `-vm through` で組んだときだけ付きます。

```text
>6 length=1213 topology=unknown next=14- next_pairs=1277
>14 length=1841 topology=unknown next=6- next_pairs=1277
```

| 項目 | 意味 |
|---|---|
| `next=番号と向き` | 配列の末尾の先に続く配列の番号。`+` はそのままの向き、`-` は逆相補にした向きで続く |
| `prev=番号と向き` | 配列の先頭の手前にある配列の番号。向きの読み方は `next` と同じ |
| `next_pairs=数` / `prev_pairs=数` | 2 つの端を結ぶリード対の数 |

上の例では、6 番の末尾の先に、逆相補にした 14 番が続きます。印は両方の配列に付きます。間の長さは書きません。数塩基重なっていることも、離れていることもあります。

## 離れた 2 か所を続けた配列

長い配列の離れた 2 か所を直接つないだ形の、短く浅い配列に付きます。コロナウイルスのサブゲノム RNA のほか、PCR でできたキメラのこともあり、どちらかは判定していません。配列は `main.fasta` にも残ります。

| 項目 | 意味 |
|---|---|
| `junction_of=番号` | 元の長い配列の番号 |
| `junction_at=位置,位置` | つなぎ目の手前と先の塩基が、長い配列のどこにあたるか (1 から数える) |
| `junction_type=種類` | `direct` (同じ向きのまま離れた所へ飛ぶ)、`inverted` (向きが逆になる) |

## 片付けた枝

読み誤りやライブラリ作りで生じた枝を、どれだけ外したかの数です。

| 項目 | 意味 |
|---|---|
| `collapsed_bubbles=数` | 読み誤りとみて多数側にまとめたバブル (短く分かれて合流する道) の数 |
| `foldback_tips=数` | 断片が折り返してできた枝の数 |
| `junction_tips=数` | 離れた所どうしが繋がってできた枝の数 |

## 少数派の違い

`-vm through` (既定) では、多数側を通した配列とは別に、少数側の配列を書きます。

```text
>2 length=39777 topology=unresolved relative_depth=1.00 component=1 foldback_tips=1 variants=1
>46 length=125 variant=minor variant_of=2 variant_at=7784 variant_fraction=0.187 variant_type=substitution rescued=true
```

| 項目 | 意味 |
|---|---|
| `variants=数` | この配列に、別に書いた少数側がいくつあるか |
| `mixture=possible` | 少数側の割合の合計が半分を超えた。株が混ざっているかもしれず、この配列のとおりの株があるとは限らない |
| `variant=minor` | 少数側の配列 |
| `variant_of=番号` / `variant_at=位置` | 多数側の配列の番号と、その中の位置 |
| `variant_fraction=割合` | 少数側の割合 (0〜1) |
| `variant_type=種類` | `substitution` (置換)、`homopolymer` (同じ塩基の連続の長さ)、`other` (そのほか) |
| `rescued=true` | 一度カットオフで落ちたものを拾い直した |
| `phase_block=番号` | 同じ番号の違いは、同じ株のものとしてまとめて通した |
| `phase_tie=true` | そのまとまりで、どちらが多数側かを決められない |
| `variant_evidence=low` | リードが少なく、読み誤りか本物の違いかを決められない違いを含む |
| `variant=branch` / `bubble=番号` | 違いの所で切って残した枝。同じ番号の枝が、同じ違いの両側にあたる |

---

[README に戻る](../README.md)
