using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;
using Tsugiki.Utilities;
using Xunit;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 段をまたいで隣り合う相のブロックを、同じ株の道にそろえる処理の単体テスト
    /// </summary>
    public sealed class BlockPhaseAlignerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 道の、違う所の前後に付ける塩基の数 (k 長 31 のとき)
        /// </summary>
        private const int C_前後 = 30;

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        #endregion

        #region フィールド

        /// <summary>
        /// リードを置くディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Directory.CreateTempSubdirectory("tsugiki_align_").FullName;

        #endregion

        #region テスト

        /// <summary>
        /// 本体が 2 つの株を繋いでいれば、断片の多い株にそろえ、今までの本体の塩基を少数側に残す
        /// </summary>
        [Fact]
        public void 食い違うブロックを多い株にそろえる()
        {
            var l_株A = Get_乱数配列(600, 71);
            var l_株B = Get_置換(l_株A, 250, 330);
            var l_本体 = Get_置換(l_株A, 330);
            List<変異の泡> l_変異群 = [Get_記録(l_本体, l_株B, 250, 251, 1, 13, 7), Get_記録(l_本体, l_株A, 330, 331, 2, 11, 10)];
            List<string> l_unitig群 = [l_本体];
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A, 13), (l_株B, 7)), 1);

            Assert.Equal(l_株A, Assert.Single(l_unitig群));
            Assert.Equal(2, l_結果.Count);
            Assert.All(l_結果, x =>
            {
                Assert.Equal(1, x.A_相のブロック);
                Assert.Contains(x.A_多数側の道, l_株A, StringComparison.Ordinal);
                Assert.Equal(23D, x.A_多数側の深さ);
                Assert.Equal(18D, x.A_少数側の深さ);
                Assert.True(x.A_Is同点);
            });
            Assert.Contains(l_結果[0].A_少数側の道, l_株B, StringComparison.Ordinal);
            Assert.Equal(l_本体[300..361], l_結果[1].A_少数側の道);
        }

        /// <summary>
        /// 本体がもう 1 つの株のものなら、断片が足りないなら、株が 4 つに割れるなら、何も変えない
        /// </summary>
        /// <param name="p_Is食い違う">本体が 2 つの株を繋いでいるか</param>
        /// <param name="p_本数">株 A と株 B の、位置ごとのリードの本数</param>
        /// <param name="p_ほかの本数">ほかの 2 つの組み合わせの、位置ごとのリードの本数</param>
        /// <param name="p_間隔">リードを取る間隔 (塩基)</param>
        [Theory]
        [InlineData(false, 4, 0, 5)]
        [InlineData(true, 1, 0, 40)]
        [InlineData(true, 4, 2, 5)]
        public void 決められない所と合っている所は変えない(bool p_Is食い違う, int p_本数, int p_ほかの本数, int p_間隔)
        {
            var l_株A = Get_乱数配列(600, 71);
            var l_株B = Get_置換(l_株A, 250, 330);
            var l_本体 = p_Is食い違う ? Get_置換(l_株A, 330) : l_株A;
            List<変異の泡> l_変異群 = [Get_記録(l_本体, l_株B, 250, 251, 1, 13, 7), Get_記録(l_本体, p_Is食い違う ? l_株A : l_株B, 330, 331, 2, 13, 7)];
            List<string> l_unitig群 = [l_本体];
            var l_ライブラリ = this.Get_間隔のライブラリ(p_間隔, (l_株A, p_本数), (l_株B, p_本数), (Get_置換(l_株A, 250), p_ほかの本数), (Get_置換(l_株A, 330), p_ほかの本数));
            Assert.Same(l_変異群, BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, l_ライブラリ, 1));
            Assert.Equal(l_本体, Assert.Single(l_unitig群));
        }

        /// <summary>
        /// 少数側が 2 本あり長さも違うブロックは、組になる道にそろえ、もう 1 本の少数側は新しい本体を親にして残す
        /// </summary>
        [Fact]
        public void 少数側が2本のブロックもそろえる()
        {
            var l_株A = Get_乱数配列(600, 72);
            var l_株B = Get_置換(l_株A, 250, 330);
            // 株 A の 338 から 3 塩基を除いた道は、リードには出ない
            var l_株C = l_株A.Remove(338, 3);
            var l_本体 = Get_置換(l_株A, 330);
            List<変異の泡> l_変異群 =
            [
                Get_記録(l_本体, l_株B, 250, 251, 1, 13, 7),
                new(l_本体[300..371], l_株C[300..368], 泡の種類.その他, 9, 4, A_Is通した: true) { A_相のブロック = 2 },
                new(l_本体[300..371], l_株A[300..371], 泡の種類.その他, 9, 8, A_Is通した: true) { A_相のブロック = 2 },
            ];
            List<string> l_unitig群 = [Util.V_逆相補(l_本体)];
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A, 13), (l_株B, 7)), 1);

            Assert.Equal(Util.V_逆相補(l_株A), Assert.Single(l_unitig群));
            Assert.Equal(3, l_結果.Count);
            Assert.All(l_結果, x => Assert.True(l_株A.Contains(x.A_多数側の道, StringComparison.Ordinal) || Util.V_逆相補(l_株A).Contains(x.A_多数側の道, StringComparison.Ordinal)));
            Assert.Equal(l_株C[300..368], l_結果[1].A_少数側の道);
            Assert.Equal(2, l_結果[1].A_相のブロック);
            Assert.Equal(Util.V_逆相補(l_本体[300..371]), l_結果[2].A_少数側の道);
        }

        /// <summary>
        /// 株が 3 つあっても、本体の道が隣の本体の道と一緒に読まれなければ、隣を本体の道と組になる塩基に替える
        /// </summary>
        [Fact]
        public void 株が3つでも本体の組み合わせが無ければそろえる()
        {
            var l_株A = Get_乱数配列(600, 75);
            // 250 と 270 の違いは別々の株が持ち、330 の違いは株 A だけが持たない
            var (l_株B, l_株C) = (Get_置換(l_株A, 250, 330), Get_置換(l_株A, 270, 330));
            var l_本体 = Get_置換(l_株A, 330);
            List<変異の泡> l_変異群 =
            [
                new(l_本体[220..301], l_株B[220..301], 泡の種類.その他, 10, 5, A_Is通した: true) { A_相のブロック = 1 },
                new(l_本体[220..301], l_株C[220..301], 泡の種類.その他, 10, 6, A_Is通した: true) { A_相のブロック = 1 },
                Get_記録(l_本体, l_株A, 330, 331, 2, 11, 10),
            ];
            List<string> l_unitig群 = [l_本体];
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A, 10), (l_株B, 5), (l_株C, 6)), 1);

            Assert.Contains(Assert.Single(l_unitig群), new[] { l_株A, l_株B, l_株C, });
            Assert.Equal(3, l_結果.Count);
            Assert.All(l_結果, x => Assert.Contains(x.A_多数側の道, l_unitig群[0], StringComparison.Ordinal));
        }

        /// <summary>
        /// そろえた所を含むほかの記録は、新しい本体の同じ所を指す (含まないものは変わらない)
        /// </summary>
        [Fact]
        public void ほかの記録も新しい本体を指す()
        {
            var l_株A = Get_乱数配列(600, 73);
            var l_株B = Get_置換(l_株A, 250, 330);
            var l_本体 = Get_置換(l_株A, 330);
            var l_拾い直し = Get_記録(l_本体, Get_置換(l_本体, 350), 350, 351, 9, 40, 3) with { A_相のブロック = null, A_Is拾い直した = true };
            List<変異の泡> l_変異群 = [Get_記録(l_本体, l_株B, 250, 251, 1, 13, 7), Get_記録(l_本体, l_株A, 330, 331, 2, 11, 10), l_拾い直し];
            List<string> l_unitig群 = [l_本体];
            List<string> l_所 = [Util.V_逆相補(l_本体[310..390]), l_本体[400..460]];
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A, 13), (l_株B, 7)), 1, l_所);

            Assert.Equal(l_株A, Assert.Single(l_unitig群));
            Assert.Equal(l_株A[320..381], l_結果[2].A_多数側の道);
            Assert.Equal(l_拾い直し.A_少数側の道, l_結果[2].A_少数側の道);
            Assert.Equal([Util.V_逆相補(l_株A[310..390]), l_株A[400..460]], l_所);
        }

        /// <summary>
        /// 3 つ続く鎖の真ん中だけが別の株なら、断片の合計で決めた株へ 3 つともそろえる。前の本体の配列はどれも残る
        /// </summary>
        /// <param name="p_真ん中の数">真ん中のブロックの本体の断片の数</param>
        /// <param name="p_Is株A">株 A にそろうか</param>
        [Theory]
        [InlineData(11, true)]
        [InlineData(60, false)]
        public void 続く鎖はまとめてそろえる(int p_真ん中の数, bool p_Is株A)
        {
            var l_株A = Get_乱数配列(700, 74);
            var l_株B = Get_置換(l_株A, 250, 300, 350);
            var l_本体 = Get_置換(l_株A, 300);
            List<変異の泡> l_変異群 = [Get_記録(l_本体, l_株B, 250, 251, 1, 13, 7), Get_記録(l_本体, l_株A, 300, 301, 2, p_真ん中の数, 10), Get_記録(l_本体, l_株B, 350, 351, 3, 13, 7)];
            List<string> l_unitig群 = [l_本体];
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A, 13), (l_株B, 7)), 1);

            Assert.Equal(p_Is株A ? l_株A : l_株B, Assert.Single(l_unitig群));
            List<string> l_後 = [.. l_unitig群, .. l_結果.Select(static x => x.A_少数側の道)];
            foreach (var l_前 in new[] { l_本体, }.Concat(l_変異群.Select(static x => x.A_少数側の道)))
            {
                Assert.All(Enumerable.Range(0, l_前.Length - C_前後), x => Assert.Contains(l_後, y => y.Contains(l_前.Substring(x, C_前後 + 1), StringComparison.Ordinal)));
            }
        }

        /// <summary>
        /// 1 つのブロックが 2 つの鎖に入り、鎖ごとに違う道を指すなら、断片の多い鎖に従う。配列の向きでは変わらない
        /// </summary>
        /// <param name="p_Is逆">配列を逆向きに渡すか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 二つの鎖に入るブロックは断片の多い鎖に従う(bool p_Is逆)
        {
            var l_本体 = Get_乱数配列(700, 76);
            // 300 から 304 のブロックは道が 3 本。前のブロックとは株 A、次のブロックとは株 C が組になる (株 C のリードは前のブロックに届かない)
            var (l_株A, l_株B, l_株C) = (Get_置換(l_本体, 300), Get_置換(l_本体, 250, 350), Get_置換(l_本体, 304));
            List<変異の泡> l_変異群 =
            [
                Get_記録(l_本体, l_株B, 250, 251, 1, 15, 7),
                Get_記録(l_本体, l_株A, 300, 305, 2, 7, 8),
                Get_記録(l_本体, l_株C, 300, 305, 2, 7, 10),
                Get_記録(l_本体, l_株B, 350, 351, 3, 18, 7),
            ];
            List<string> l_unitig群 = [p_Is逆 ? Util.V_逆相補(l_本体) : l_本体];
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A, 8), (l_株B, 7), (l_株C[240..], 20)), 1);

            Assert.Equal(p_Is逆 ? Util.V_逆相補(l_株C) : l_株C, Assert.Single(l_unitig群));
            Assert.Equal(4, l_結果.Count);
        }

        /// <summary>
        /// 株が半々に近いブロックは、断片が少なくてもそろえる。相のブロックの番号はまとめない
        /// </summary>
        /// <param name="p_少数側">次のブロックの少数側の断片の数 (本体は 20)</param>
        /// <param name="p_Isそろえる">そろえるか</param>
        [Theory]
        [InlineData(19, true)]
        [InlineData(9, false)]
        public void 半々に近ければ断片が少なくてもそろえる(int p_少数側, bool p_Isそろえる)
        {
            var l_株A = Get_乱数配列(600, 77);
            var l_株B = Get_置換(l_株A, 250, 330);
            var l_本体 = Get_置換(l_株A, 330);
            List<変異の泡> l_変異群 = [Get_記録(l_本体, l_株B, 250, 251, 1, 30, 10), Get_記録(l_本体, l_株A, 330, 331, 2, 20, p_少数側)];
            List<string> l_unitig群 = [l_本体];

            // 両方を読むリードは、株 A の 1 本だけ
            var l_結果 = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((l_株A[215..365], 1)), 1);

            Assert.Equal(p_Isそろえる ? l_株A : l_本体, Assert.Single(l_unitig群));
            Assert.Equal([1, 2], l_結果.Select(static x => x.A_相のブロック!.Value).Order());
            if (p_Isそろえる)
            {
                var l_次 = l_結果.Single(static x => x.A_相のブロック == 2);
                Assert.Equal((19D, 20D, true), (l_次.A_多数側の深さ, l_次.A_少数側の深さ, l_次.A_Is同点));
                Assert.Contains(l_次.A_少数側の道, l_本体, StringComparison.Ordinal);
            }
        }

        /// <summary>
        /// 端の違いを読み誤ったリードでも、ブロックの中のほかの違いを読んでいれば従う。道が 3 本のブロックは変えない
        /// </summary>
        /// <param name="p_Is道が3本">次のブロックに、もう 1 本の少数側があるか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void 端でない違いでもそろえる(bool p_Is道が3本)
        {
            var l_株A = Get_乱数配列(600, 78);
            var l_株B = Get_置換(l_株A, 240, 275, 330);
            var l_本体 = Get_置換(l_株A, 330);
            List<変異の泡> l_変異群 = [Get_記録(l_本体, l_株B, 240, 276, 1, 30, 28), Get_記録(l_本体, l_株A, 330, 331, 2, 20, 19)];
            if (p_Is道が3本)
            {
                l_変異群.Add(l_変異群[1] with { A_少数側の道 = Get_置換(l_変異群[1].A_少数側の道, C_前後 + 1), A_少数側の深さ = 5D });
            }

            // 275 のすぐ隣 (279) を読み誤っていて、端の窓とは合わない
            List<string> l_unitig群 = [l_本体];
            _ = BlockPhaseAligner.Get_そろえた変異(ref l_unitig群, l_変異群, this.Get_ライブラリ((Get_置換(l_株A, 279)[205..355], 1)), 1);
            Assert.Equal(p_Is道が3本 ? l_本体 : l_株A, Assert.Single(l_unitig群));
        }

        /// <summary>
        /// 少ない断片の並びは、9 割以上が同じ並びのときだけ使う
        /// </summary>
        /// <param name="p_同じ">本体どうし、または少数側どうしの断片の数</param>
        /// <param name="p_食い違い">本体と少数側の断片の数</param>
        /// <param name="p_正解">本体どうしが別々の株か (決められなければ null)</param>
        [Theory]
        [InlineData(0, 0, null)]
        [InlineData(1, 0, false)]
        [InlineData(0, 1, true)]
        [InlineData(1, 1, null)]
        [InlineData(1, 8, null)]
        [InlineData(1, 9, true)]
        public void 少ない断片の並びを決める(int p_同じ, int p_食い違い, bool? p_正解)
        {
            var l_数え = new BlockPhaseAligner.道の組の数え();
            for (var l_番 = 0; l_番 < p_同じ + p_食い違い; l_番++)
            {
                l_数え.V_足す(l_番 % 2, l_番 < p_同じ ? l_番 % 2 : 1 - (l_番 % 2), l_番, true);
            }

            Assert.Equal(p_正解, BlockPhaseAligner.Get_弱いつながり(l_数え)?.A_Is食い違う);
        }

        #endregion

        #region 後片付け

        /// <inheritdoc/>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, recursive: true);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 相のブロック 1 つの記録を作る (道は違う所の前後に C_前後 塩基ずつ)
        /// </summary>
        /// <param name="p_本体">本体</param>
        /// <param name="p_もう一方">少数側の塩基を持つ配列 (本体と同じ長さ)</param>
        /// <param name="p_始まり">違う所の始まり</param>
        /// <param name="p_終わり">違う所の終わり (その次)</param>
        /// <param name="p_番号">相のブロックの番号</param>
        /// <param name="p_多数側">本体の断片の数</param>
        /// <param name="p_少数側">少数側の断片の数</param>
        /// <returns>記録</returns>
        private static 変異の泡 Get_記録(string p_本体, string p_もう一方, int p_始まり, int p_終わり, int p_番号, int p_多数側, int p_少数側)
        {
            var (l_頭, l_尾) = (p_本体[(p_始まり - C_前後)..p_始まり], p_本体[p_終わり..(p_終わり + C_前後)]);
            return new 変異の泡(l_頭 + p_本体[p_始まり..p_終わり] + l_尾, l_頭 + p_もう一方[p_始まり..p_終わり] + l_尾, 泡の種類.置換, p_多数側, p_少数側, A_Is通した: true) { A_相のブロック = p_番号 };
        }

        /// <summary>
        /// 5 塩基ずつずらしたリードのライブラリを作る
        /// </summary>
        /// <param name="p_株群">株の配列と、位置ごとのリードの本数</param>
        /// <returns>ライブラリ (シングルエンド)</returns>
        private List<(string A_順リード, string A_逆リード)> Get_ライブラリ(params (string A_配列, int A_本数)[] p_株群)
        {
            return this.Get_間隔のライブラリ(5, p_株群);
        }

        /// <summary>
        /// 決めた間隔でずらし、向きを交互にしたリードのライブラリを作る
        /// </summary>
        /// <param name="p_間隔">リードを取る間隔 (塩基)</param>
        /// <param name="p_株群">株の配列と、位置ごとのリードの本数</param>
        /// <returns>ライブラリ (シングルエンド)</returns>
        private List<(string A_順リード, string A_逆リード)> Get_間隔のライブラリ(int p_間隔, params (string A_配列, int A_本数)[] p_株群)
        {
            List<string> l_行 = [];
            foreach (var (l_配列, l_本数) in p_株群)
            {
                for (var l_番 = 0; (l_番 * p_間隔) + C_リード長 <= l_配列.Length; l_番++)
                {
                    for (var l_回 = 0; l_回 < l_本数; l_回++)
                    {
                        var l_リード = l_配列.Substring(l_番 * p_間隔, C_リード長);
                        l_行.AddRange(["@r", (l_番 + l_回) % 2 == 0 ? l_リード : Util.V_逆相補(l_リード), "+", new string('I', C_リード長)]);
                    }
                }
            }

            var l_パス = Path.Combine(this._作業ディレクトリ, Guid.NewGuid().ToString("N") + ".fastq");
            File.WriteAllLines(l_パス, l_行);
            return [(l_パス, string.Empty)];
        }

        /// <summary>
        /// 決めた位置の塩基を置き換える (A↔C、G↔T)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置群">位置</param>
        /// <returns>置き換えた配列</returns>
        private static string Get_置換(string p_配列, params int[] p_位置群)
        {
            var l_文字群 = p_配列.ToCharArray();
            foreach (var l_位置 in p_位置群)
            {
                l_文字群[l_位置] = "CATG"["ACGT".IndexOf(l_文字群[l_位置], StringComparison.Ordinal)];
            }

            return new string(l_文字群);
        }

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
