using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// PairOverlapJoiner (リード対で相手が決まる端を、端どうしの重なりで繋ぐ) のテスト
    /// </summary>
    public class PairOverlapJoinerTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// 挿入長 (位置ごとに 0〜20 塩基ずつ変える)
        /// </summary>
        private const int C_挿入長 = 200;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 端どうしがぴったり重なる配列を、向きがばらばらでも 1 本に繋ぐ
        /// </summary>
        /// <param name="p_Is逆">後の配列を逆相補で渡すか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void ぴったりの重なりで繋ぐ(bool p_Is逆)
        {
            var l_ゲノム = Get_乱数配列(800, 1);
            var l_後 = l_ゲノム[400..];
            var l_結果 = Get_繋いだ結果([l_ゲノム[..415], p_Is逆 ? Util.V_逆相補(l_後) : l_後,], Get_対(l_ゲノム), [], out var l_所);
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(l_結果));
            Assert.Contains(Assert.Single(l_所), l_ゲノム, StringComparison.Ordinal);
        }

        /// <summary>
        /// 重なりの中の食い違う 1 塩基は、リードに多く出るほうを使う
        /// </summary>
        /// <param name="p_Is前が多い">前の配列の塩基を読むリードのほうが多いか</param>
        /// <param name="p_Is逆">前の配列を逆相補で渡すか</param>
        [Theory]
        [InlineData(true, false)]
        [InlineData(false, false)]
        [InlineData(false, true)]
        public void 食い違う塩基は多いほうを使う(bool p_Is前が多い, bool p_Is逆)
        {
            var l_ゲノム = Get_乱数配列(800, 2);
            var l_違うゲノム = Get_変えた配列(l_ゲノム, 440);
            // 前の配列は 400〜480 で後の配列と重なり、440 番だけが違う
            var l_前 = l_ゲノム[..480];
            var l_リード群 = Enumerable.Repeat(l_ゲノム[420..465], p_Is前が多い ? 5 : 2).Concat(Enumerable.Repeat(l_違うゲノム[420..465], p_Is前が多い ? 2 : 5)).ToList();
            var l_結果 = Get_繋いだ結果([p_Is逆 ? Util.V_逆相補(l_前) : l_前, l_違うゲノム[400..],], Get_対(l_ゲノム), l_リード群, out _);
            Assert.Equal(UnitigBuilder.Get_正規向き(p_Is前が多い ? l_ゲノム : l_違うゲノム), Assert.Single(l_結果));
        }

        /// <summary>
        /// 重なりの先まで読むリードが、相手の配列と合えば繋ぎ、合わなければ繋がない
        /// </summary>
        /// <param name="p_Is合う">リードが相手の配列と合うか</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 先を読むリードが合わなければ繋がない(bool p_Is合う)
        {
            var l_ゲノム = Get_乱数配列(800, 3);
            List<string> l_配列群 = [l_ゲノム[..415], l_ゲノム[400..],];
            var l_リード = l_ゲノム[370..415] + (p_Is合う ? l_ゲノム[415..440] : Get_乱数配列(25, 4));
            Assert.Equal(p_Is合う ? 1 : 2, Get_繋いだ結果(l_配列群, Get_対(l_ゲノム), [l_リード, Util.V_逆相補(l_リード),], out _).Count);
        }

        /// <summary>
        /// 対の数が足りないときと、対の距離が重なりの長さと合わないときは繋がない
        /// </summary>
        [Fact]
        public void 対が合わなければ繋がない()
        {
            var l_ゲノム = Get_乱数配列(800, 5);
            List<string> l_配列群 = [l_ゲノム[..415], l_ゲノム[400..],];
            var l_対群 = Get_対(l_ゲノム);
            // 切れ目をまたがない対だけにする
            Assert.Equal(l_配列群, Get_繋いだ結果(l_配列群, [.. l_対群.Where(static (_, x) => x is < 170 or > 420)], [], out _));
            // 端の間が、本当は 190 塩基離れているゲノムから取った対
            var l_離れたゲノム = l_ゲノム[..415] + Get_乱数配列(160, 6) + l_ゲノム[400..];
            Assert.Equal(l_配列群, Get_繋いだ結果(l_配列群, Get_対(l_離れたゲノム), [], out _));
        }

        /// <summary>
        /// 重なりの長さが 1 通りに決まるときだけ返す
        /// </summary>
        [Fact]
        public void 重なりが決まらなければ返さない()
        {
            var (l_甲, l_乙, l_単位, l_重なり) = (Get_乱数配列(200, 7), Get_乱数配列(200, 8), Get_乱数配列(13, 9), Get_乱数配列(80, 10));
            Assert.Equal(12, PairOverlapJoiner.Get_重なり(l_甲 + l_重なり[..12], l_重なり[..12] + l_乙)?.A_長さ);
            Assert.Null(PairOverlapJoiner.Get_重なり(l_甲 + l_重なり[..11], l_重なり[..11] + l_乙));
            // 13 塩基と 26 塩基の 2 通りに重なる
            Assert.Null(PairOverlapJoiner.Get_重なり(l_甲 + l_単位 + l_単位, l_単位 + l_単位 + l_乙));
            // 重なりは 1 通りでも、3 塩基の単位の繰り返し
            Assert.Null(PairOverlapJoiner.Get_重なり(l_甲 + "T" + "GCAGCAGCAGCA", "GCAGCAGCAGCA" + "T" + l_乙));
            // 違いが 1 か所なら 50 塩基以上で、違いが端に近くないこと
            Assert.Equal([40], PairOverlapJoiner.Get_重なり(l_甲 + l_重なり, Get_変えた配列(l_重なり, 40) + l_乙)?.A_違い群);
            Assert.Null(PairOverlapJoiner.Get_重なり(l_甲 + l_重なり, Get_変えた配列(l_重なり, 10) + l_乙));
            Assert.Null(PairOverlapJoiner.Get_重なり(l_甲 + l_重なり[..45], Get_変えた配列(l_重なり[..45], 22) + l_乙));
        }

        /// <summary>
        /// 繋いでよい配列を渡したときは、ほかの配列とは繋がない
        /// </summary>
        [Fact]
        public void 繋いでよい配列どうしだけを繋ぐ()
        {
            var l_ゲノム = Get_乱数配列(1_200, 11);
            List<string> l_配列群 = [l_ゲノム[..415], l_ゲノム[400..815], l_ゲノム[800..],];
            var l_結果 = Get_繋いだ結果(l_配列群, Get_対(l_ゲノム), [], out _, l_配列群.Skip(1).ToHashSet(StringComparer.Ordinal));
            Assert.Equal(new[] { l_ゲノム[..415], UnitigBuilder.Get_正規向き(l_ゲノム[400..]), }.Order(StringComparer.Ordinal), l_結果);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 深さを揃えて繋ぐ
        /// </summary>
        private static List<string> Get_繋いだ結果(List<string> p_配列群, List<(string A_順リード, string A_逆リード)> p_対群, List<string> p_リード群, out List<string> p_所, IReadOnlySet<string>? p_繋いでよい群 = null)
        {
            return PairOverlapJoiner.Get_繋いだ配列群(p_配列群, C_k長, () => [.. PairLinkJoiner.Get_頭の対群(p_対群)], () => p_リード群, static x => [.. x.Select(static _ => 100D)], 2, out p_所, p_繋いでよい群);
        }

        /// <summary>
        /// 1 塩基ずつずらした位置から、30 塩基のリードの対を取る
        /// </summary>
        private static List<(string A_順リード, string A_逆リード)> Get_対(string p_ゲノム)
        {
            return [.. Enumerable.Range(0, p_ゲノム.Length - C_挿入長 - 20).Select(x => (p_ゲノム[x..(x + 30)], Util.V_逆相補(p_ゲノム[(x + C_挿入長 + (x * 7 % 21) - 30)..(x + C_挿入長 + (x * 7 % 21))])))];
        }

        /// <summary>
        /// 1 塩基だけ変える
        /// </summary>
        private static string Get_変えた配列(string p_配列, int p_位置)
        {
            return p_配列[..p_位置] + (p_配列[p_位置] == 'A' ? 'C' : 'A') + p_配列[(p_位置 + 1)..];
        }

        /// <summary>
        /// 種を決めた乱数で塩基列を作る
        /// </summary>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)])]);
        }

        #endregion
    }
}
