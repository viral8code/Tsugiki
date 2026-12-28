using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// PairDistanceChecker (繋いだ所を、またぐリード対の数と距離で点検する) のテスト
    /// </summary>
    public class PairDistanceCheckerTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 断片長の平均 (対ごとに標準偏差 30 塩基で揺らす)
        /// </summary>
        private const int C_断片長 = 300;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 正しく繋いだ所には印を付けず、位置を 1 から数えて返す。逆向きに渡した所も見つける
        /// </summary>
        [Fact]
        public void 正しい所は疑わない()
        {
            var l_ゲノム = Get_乱数配列(8_000, 1);
            var l_結果群 = Get_結果群([l_ゲノム], false, [Get_所(l_ゲノム, 2_000), Util.V_逆相補(Get_所(l_ゲノム, 4_000)), Get_所(l_ゲノム, 6_000),], Get_対(l_ゲノム, 1));
            Assert.Equal([2_001, 4_001, 6_001,], l_結果群.Select(static x => x.A_位置));
            Assert.All(l_結果群, static x => Assert.Equal(点検の判定.合う, x.A_判定));
            Assert.All(l_結果群, static x => Assert.InRange(x.A_実際 / x.A_見込み, 0.7D, 1.4D));
        }

        /// <summary>
        /// 間の塩基を落とした所と、縦に 1 回余分に書いた所は疑う
        /// </summary>
        /// <param name="p_増減">足した塩基数 (負なら落とした塩基数)</param>
        [Theory]
        [InlineData(-100)]
        [InlineData(-40)]
        [InlineData(40)]
        [InlineData(100)]
        public void 長さを誤った所を疑う(int p_増減)
        {
            var l_ゲノム = Get_乱数配列(8_000, 2);
            var l_組んだ配列 = l_ゲノム[..4_000] + l_ゲノム[(4_000 - p_増減)..];
            var l_結果 = Assert.Single(Get_結果群([l_組んだ配列], false, [Get_所(l_組んだ配列, 4_000)], Get_対(l_ゲノム, 1)));
            Assert.True(l_結果.A_Is疑わしい);
            Assert.Equal(4_001, l_結果.A_位置);
            Assert.InRange(l_結果.A_ずれ, p_増減 - 10, p_増減 + 10);
        }

        /// <summary>
        /// 断片長が広く散り、塩基を落としても距離の中央値が動かないライブラリでも、またぐ対の数の減りから疑う
        /// </summary>
        /// <param name="p_落とす数">落とした塩基数</param>
        [Theory]
        [InlineData(0)]
        [InlineData(100)]
        public void 断片長が散っていても落とした所を疑う(int p_落とす数)
        {
            var l_ゲノム = Get_乱数配列(20_000, 10);
            var l_乱数 = new Random(11);
            var l_組んだ配列 = l_ゲノム[..10_000] + l_ゲノム[(10_000 + p_落とす数)..];
            // 50 塩基より先が指数分布になる断片長 (平均 200) では、またぐ対の距離の分布は、落とした数によらず同じ形になる
            var l_対群 = Enumerable.Range(0, 60_000).Select(_ => (A_始め: l_乱数.Next(l_ゲノム.Length), A_長さ: 50 - (int)(150D * Math.Log(1D - l_乱数.NextDouble())))).Where(x => x.A_始め + x.A_長さ <= l_ゲノム.Length).Select(x => (l_ゲノム.Substring(x.A_始め, 50), Util.V_逆相補(l_ゲノム.Substring(x.A_始め + x.A_長さ - 50, 50)))).ToList();
            Assert.Equal(p_落とす数 > 0, Assert.Single(Get_結果群([l_組んだ配列], false, [Get_所(l_組んだ配列, 10_000)], l_対群)).A_Is疑わしい);
        }

        /// <summary>
        /// 断片の取れにくい谷でまたぐ対が減っただけの所は疑わない。同じだけ対が減っても、塩基が落ちていれば疑う
        /// </summary>
        /// <param name="p_Is谷">谷か (偽なら塩基を落とす)</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 谷で対が減っただけの所は疑わない(bool p_Is谷)
        {
            var l_ゲノム = Get_乱数配列(20_000, 14);
            var l_乱数 = new Random(15);
            // 断片長が広く散る (50 塩基より先が平均 150 の指数分布) と、谷と欠けは、またぐ対の数と距離だけでは見分けられない
            var l_対群 = Enumerable.Range(0, 60_000).Select(_ => (A_始め: l_乱数.Next(l_ゲノム.Length), A_長さ: 50 - (int)(150D * Math.Log(1D - l_乱数.NextDouble())))).Where(x => x.A_始め + x.A_長さ <= l_ゲノム.Length)
                .Where(x => !p_Is谷 || x.A_始め > 10_000 || x.A_始め + x.A_長さ < 10_000 || l_乱数.NextDouble() < 0.5D).Select(x => (l_ゲノム.Substring(x.A_始め, 50), Util.V_逆相補(l_ゲノム.Substring(x.A_始め + x.A_長さ - 50, 50)))).ToList();
            var l_組んだ配列 = p_Is谷 ? l_ゲノム : l_ゲノム[..10_000] + l_ゲノム[10_100..];
            var l_結果 = Assert.Single(Get_結果群([l_組んだ配列], false, [Get_所(l_組んだ配列, 10_000)], l_対群));
            Assert.InRange(l_結果.A_実際 / l_結果.A_見込み, 0.3D, 0.75D);
            Assert.Equal(!p_Is谷, l_結果.A_Is疑わしい);
        }

        /// <summary>
        /// 大きく落とした所で、またぐ対が数組しか残らなくても、見込みに足りないことを証拠にして疑う
        /// </summary>
        [Fact]
        public void 対が数組しか残らなくても落とした所を疑う()
        {
            var l_ゲノム = Get_乱数配列(20_000, 12);
            var l_組んだ配列 = l_ゲノム[..10_000] + l_ゲノム[10_215..];
            var l_結果 = Assert.Single(Get_結果群([l_組んだ配列], false, [Get_所(l_組んだ配列, 10_000)], Get_対(l_ゲノム, 3)));
            Assert.InRange(l_結果.A_実際, 1, PairDistanceChecker.C_位置の種類の下限 - 1);
            Assert.True(l_結果.A_見込み >= PairDistanceChecker.C_位置の種類の下限);
            Assert.True(l_結果.A_Is疑わしい);
        }

        /// <summary>
        /// 余分に書いた塩基で両側が離れ、またぐ対の見込みがほとんどない所でも、実際の対が渡っていれば見て疑う
        /// </summary>
        [Fact]
        public void 見込みがなくても対が渡っていれば余分に書いた所を疑う()
        {
            // 両側の置ける位置は 362 塩基以上離れ、断片長 300 (標準偏差 30) の対はわずかしか見込まれない
            var l_ゲノム = Get_乱数配列(20_000, 13);
            var l_組んだ配列 = l_ゲノム[..10_000] + l_ゲノム[9_820..];
            var l_結果 = Assert.Single(Get_結果群([l_組んだ配列], false, [Get_所(l_組んだ配列, 10_000)], Get_対(l_ゲノム, 1)));
            Assert.True(l_結果.A_見込み < PairDistanceChecker.C_見込みの下限);
            Assert.Equal(点検の判定.距離が合わない, l_結果.A_判定);
            Assert.InRange(l_結果.A_ずれ, 170, 190);
        }

        /// <summary>
        /// 別の所の配列へ繋いだ所は、またぐ対がないので疑う
        /// </summary>
        [Fact]
        public void 別の所へ繋いだ所を疑う()
        {
            var (l_甲, l_乙) = (Get_乱数配列(6_000, 3), Get_乱数配列(6_000, 4));
            string[] l_配列群 = [l_甲[..3_000] + l_乙[3_000..], l_乙[..3_000] + l_甲[3_000..],];
            var l_結果群 = Get_結果群(l_配列群, false, [.. l_配列群.Select(static x => Get_所(x, 3_000))], [.. Get_対(l_甲, 1), .. Get_対(l_乙, 1),]);
            Assert.Equal([0, 1,], l_結果群.Select(static x => x.A_配列番号));
            Assert.All(l_結果群, static x => Assert.Equal(点検の判定.対がない, x.A_判定));
        }

        /// <summary>
        /// 環の継ぎ目にかかる所も、継ぎ目の両側の対で見る
        /// </summary>
        /// <param name="p_落とす数">継ぎ目で落とした塩基数</param>
        [Theory]
        [InlineData(0)]
        [InlineData(80)]
        public void 環の継ぎ目にかかる所も見る(int p_落とす数)
        {
            var l_環 = Get_乱数配列(6_000, 5);
            var l_組んだ環 = l_環[p_落とす数..];
            var l_所 = l_組んだ環[^C_k長..] + l_組んだ環[..C_k長];
            var l_結果 = Assert.Single(Get_結果群([l_組んだ環], true, [l_所], Get_対(l_環 + l_環[..500], 1)));
            Assert.Equal(1, l_結果.A_位置);
            Assert.Equal(p_落とす数 > 0, l_結果.A_Is疑わしい);
            Assert.NotEqual(点検の判定.見えない, l_結果.A_判定);
        }

        /// <summary>
        /// 対が浅い、比べる所が足りない、対がないときは、誤った所でも判定しない
        /// </summary>
        /// <param name="p_長さ">ゲノムの長さ</param>
        /// <param name="p_間隔">対の始まりの間隔</param>
        [Theory]
        [InlineData(40_000, 60)]
        [InlineData(1_600, 1)]
        [InlineData(8_000, 10_000)]
        public void 根拠が足りなければ判定しない(int p_長さ, int p_間隔)
        {
            var l_ゲノム = Get_乱数配列(p_長さ, 6);
            var l_組んだ配列 = l_ゲノム[..(p_長さ / 2)] + l_ゲノム[((p_長さ / 2) + 100)..];
            var l_結果 = Assert.Single(Get_結果群([l_組んだ配列], false, [Get_所(l_組んだ配列, p_長さ / 2)], Get_対(l_ゲノム, p_間隔)));
            Assert.Equal(点検の判定.見えない, l_結果.A_判定);
        }

        /// <summary>
        /// 繋いだ所がないか、配列の中に見つからなければ何も返さない
        /// </summary>
        [Fact]
        public void 所がなければ空を返す()
        {
            var l_ゲノム = Get_乱数配列(8_000, 7);
            Assert.Empty(Get_結果群([l_ゲノム], false, [], Get_対(l_ゲノム, 1)));
            Assert.Empty(Get_結果群([l_ゲノム], false, [Get_乱数配列(42, 8)], Get_対(l_ゲノム, 1)));
        }

        /// <summary>
        /// 疑わしい所があるときだけ、見出しに位置を書く
        /// </summary>
        [Fact]
        public void 見出しに疑わしい位置を書く()
        {
            var l_配列 = new 形を決めた配列("ACGT", 配列の形.断片) { A_対で繋いだ数 = 3, A_少数側の数 = 1 };
            Assert.Equal("1 length=4 topology=unknown paired=3 variants=1", AssemblyApplication.Get_見出し(1, l_配列));
            Assert.Equal("1 length=4 topology=unknown paired=3 suspect_joins=120,3456 variants=1", AssemblyApplication.Get_見出し(1, l_配列 with { A_疑わしい繋ぎの位置群 = [120, 3_456,] }));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 点検した結果
        /// </summary>
        /// <param name="p_配列群">組んだ配列</param>
        /// <param name="p_Is環">どれも環か</param>
        /// <param name="p_所群">繋いだ所</param>
        /// <param name="p_対群">リード対</param>
        /// <returns>結果</returns>
        private static List<繋ぎの点検> Get_結果群(string[] p_配列群, bool p_Is環, string[] p_所群, List<(string A_順リード, string A_逆リード)> p_対群)
        {
            return PairDistanceChecker.Get_点検の結果群(p_配列群, [.. p_配列群.Select(_ => p_Is環)], p_所群, C_k長, [.. PairLinkJoiner.Get_頭の対群(p_対群)]);
        }

        /// <summary>
        /// 位置の両側の k 塩基ずつを切り出す
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_位置">繋いだ位置</param>
        /// <returns>繋いだ所の配列</returns>
        private static string Get_所(string p_配列, int p_位置)
        {
            return p_配列[(p_位置 - C_k長)..(p_位置 + C_k長)];
        }

        /// <summary>
        /// 断片長が正規分布で揺れる対を、同じ間隔の始まりから作る (R1 と R2 は交互に入れ替える)
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_間隔">始まりの間隔</param>
        /// <returns>リード対</returns>
        private static List<(string A_順リード, string A_逆リード)> Get_対(string p_ゲノム, int p_間隔)
        {
            var l_乱数 = new Random(9);
            List<(string A_順リード, string A_逆リード)> l_対群 = [];
            for (var l_始め = 0; l_始め < p_ゲノム.Length; l_始め += p_間隔)
            {
                var l_揺れ = 30D * Math.Sqrt(-2D * Math.Log(1D - l_乱数.NextDouble())) * Math.Cos(2D * Math.PI * l_乱数.NextDouble());
                var l_終わり = l_始め + C_断片長 + (int)l_揺れ;
                if (l_終わり <= p_ゲノム.Length)
                {
                    var (l_左, l_右) = (p_ゲノム.Substring(l_始め, 50), Util.V_逆相補(p_ゲノム.Substring(l_終わり - 50, 50)));
                    l_対群.Add((l_対群.Count & 1) == 0 ? (l_左, l_右) : (l_右, l_左));
                }
            }

            return l_対群;
        }

        /// <summary>
        /// 乱数の配列を作る (種が同じなら同じ配列)
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        #endregion
    }
}
