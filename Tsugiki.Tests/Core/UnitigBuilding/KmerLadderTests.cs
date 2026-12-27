using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// 小さい k から順に組むかどうかと、足す配列の書き出しの検証
    /// </summary>
    public class KmerLadderTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 検証に使う k 長
        /// </summary>
        private const int C_k長 = 21;

        #endregion

        #region 内部変数

        /// <summary>
        /// 検証用の作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), $"tsugiki_ladder_{Guid.NewGuid():N}");

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 作業ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            if (Directory.Exists(this._作業ディレクトリ))
            {
                Directory.Delete(this._作業ディレクトリ, recursive: true);
            }

            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 索引で両側が行き止まりになる隙間は、足りない k-mer だけを含む区間として返す
        /// </summary>
        [Fact]
        public void V_行き止まりの隙間を返す()
        {
            var l_配列 = Get_乱数配列(300, 1);
            using var l_索引 = this.Get_索引(l_配列[..140], l_配列[150..]);

            // 始まりが 120〜149 番の 30 個の k-mer が足りない
            Assert.Equal([l_配列[120..170]], KmerLadder.Get_足りない区間群([l_配列], l_索引, C_k長));
        }

        /// <summary>
        /// 両側とも別の道へ続いている所 (リードにない株の組み合わせ) は返さない
        /// </summary>
        [Fact]
        public void V_両側が続いている所は返さない()
        {
            var l_配列 = Get_乱数配列(300, 2);
            var l_違い = l_配列[..150] + (l_配列[150] == 'A' ? 'C' : 'A') + l_配列[151..];
            using var l_索引 = this.Get_索引(l_配列);

            Assert.Empty(KmerLadder.Get_足りない区間群([l_違い, l_配列], l_索引, C_k長));
        }

        /// <summary>
        /// 索引に k-mer が 1 つもない配列は、全体を返す
        /// </summary>
        [Fact]
        public void V_索引にない配列は全体を返す()
        {
            var l_配列 = Get_乱数配列(250, 3);
            using var l_索引 = this.Get_索引(Get_乱数配列(250, 4));

            Assert.Equal([l_配列], KmerLadder.Get_足りない区間群([l_配列], l_索引, C_k長));
        }

        /// <summary>
        /// 繋がりのない小片だけを除き、長い配列は残す
        /// </summary>
        [Fact]
        public void V_繋がりのない小片だけを除く()
        {
            var l_長い = Get_乱数配列(KmerLadder.C_残す最短, 5);
            using var l_索引 = this.Get_索引(l_長い, Get_乱数配列(KmerLadder.C_残す最短 - 1, 6));

            Assert.Equal(1, KmerLadder.V_除く_小片(l_索引, C_k長));
            Assert.Equal(KmerLadder.C_残す最短 - C_k長 + 1, l_索引.A_信頼kmer数);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_長い)], UnitigBuilder.Get_unitig群(l_索引));
        }

        /// <summary>
        /// 環は、組み上げの k の k-mer が継ぎ目を跨ぐように頭を足し、短い配列は除く
        /// </summary>
        [Fact]
        public void V_環は継ぎ目を跨ぐように頭を足す()
        {
            var l_本体 = Get_乱数配列(400, 7);
            var l_環 = l_本体 + l_本体[..(C_k長 - 1)];
            var l_線 = Get_乱数配列(300, 8);

            Assert.Equal([l_本体 + l_本体[..62], l_線], KmerLadder.Get_使う配列群([l_環, l_線, l_線[..199]], C_k長, 63));
        }

        /// <summary>
        /// 深さが線より浅いときだけ働く
        /// </summary>
        /// <param name="p_深さ">深さの見積り</param>
        /// <param name="p_期待">働くか</param>
        [Theory]
        [InlineData(0UL, false)]
        [InlineData(1UL, true)]
        [InlineData(49UL, true)]
        [InlineData(50UL, false)]
        public void V_浅いときだけ働く(ulong p_深さ, bool p_期待)
        {
            Assert.Equal(p_期待, KmerLadder.Is働く(Get_引数(63), p_深さ));
        }

        /// <summary>
        /// 残る k-mer が上限を超えたときだけ、多すぎるとみなす
        /// </summary>
        /// <param name="p_kmer数">残った k-mer の数</param>
        /// <param name="p_期待">多すぎるか</param>
        [Theory]
        [InlineData(3_000_000, false)]
        [InlineData(3_000_001, true)]
        public void V_ウイルスのゲノムより多ければやめる(int p_kmer数, bool p_期待)
        {
            Assert.Equal(p_期待, KmerLadder.Is多すぎる(p_kmer数));
        }

        /// <summary>
        /// k やカットオフの指定、切る書き方、アンプリコン、小さい k では働かない
        /// </summary>
        [Fact]
        public void V_指定やほかの書き方では働かない()
        {
            var l_k指定 = new Parameters();
            l_k指定.Set_指定k長(63);
            var l_カットオフ指定 = Get_引数(63);
            l_カットオフ指定.A_kmerカットオフ = 2UL;
            var l_切る = Get_引数(63);
            l_切る.A_変異の書き方 = 変異の書き方.切る;
            var l_アンプリコン = Get_引数(63);
            l_アンプリコン.A_Isアンプリコン = true;

            Assert.All([l_k指定, l_カットオフ指定, l_切る, l_アンプリコン, Get_引数(45)], static x => Assert.False(KmerLadder.Is働く(x, 20UL)));
        }

        /// <summary>
        /// 写しの k とカットオフを変えても、元の設定は変わらない
        /// </summary>
        [Fact]
        public void V_写しを変えても元は変わらない()
        {
            var l_元 = Get_引数(63);
            var l_写し = l_元.Get_kを変えた写し(25, 2UL);

            Assert.Equal((25, 2UL, true), (l_写し.A_k長, l_写し.A_kmerカットオフ, l_写し.A_Iskmerカットオフ明示指定));
            Assert.Equal((63, false), (l_元.A_k長, l_元.A_Iskmerカットオフ明示指定));
            Assert.False(l_元.Get_kを変えた写し(45, 0UL).A_Iskmerカットオフ明示指定);
        }

        /// <summary>
        /// 配列ごとに、決めた回数だけ書く
        /// </summary>
        [Fact]
        public void V_決めた回数だけ書く()
        {
            var l_パス = Path.Combine(Path.GetTempPath(), $"tsugiki_ladder_{Guid.NewGuid():N}.fastq");
            try
            {
                KmerLadder.V_書き出し(["ACGT", "GGA"], 3UL, l_パス);

                Assert.Equal(["ACGT", "ACGT", "ACGT", "GGA", "GGA", "GGA"], FastqReader.Get_生リード列([l_パス]));
            }
            finally
            {
                File.Delete(l_パス);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数シードを決めて塩基配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_乱数シード">乱数シード</param>
        /// <returns>塩基配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_乱数シード)
        {
            var l_乱数 = new Random(p_乱数シード);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 配列の k-mer を 3 回ずつ入れ、カットオフ 2 を掛けた索引を作る
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <returns>索引</returns>
        private TrustedKmerIndex Get_索引(params string[] p_配列群)
        {
            ConfigurationManager.A_実行時引数 = new Parameters { A_k長 = C_k長, A_スレッド数 = 1 };
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            var l_索引 = new TrustedKmerIndex(this._作業ディレクトリ, C_k長);
            foreach (var l_塩基列 in p_配列群.Select(Util.V_変換_塩基列))
            {
                for (var l_位置 = 0; l_位置 + C_k長 <= l_塩基列.Length; l_位置++)
                {
                    for (var l_回 = 0; l_回 < 3; l_回++)
                    {
                        l_索引.V_登録(l_塩基列.AsSpan(l_位置, C_k長));
                    }
                }
            }

            l_索引.V_適用_カットオフ(2UL);
            return l_索引;
        }

        /// <summary>
        /// k を自動で決めた設定を作る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        /// <returns>設定</returns>
        private static Parameters Get_引数(int p_k長)
        {
            var l_引数 = new Parameters();
            l_引数.Set_推定k長(p_k長);
            return l_引数;
        }

        #endregion
    }
}
