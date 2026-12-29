using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// NeighborMarker (繋げなかった端に、リード対で決まる隣の番号を書く) のテスト
    /// </summary>
    public class NeighborMarkerTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 38;

        /// <summary>
        /// 挿入長 (位置ごとに 0〜20 塩基ずつ変える)
        /// </summary>
        private const int C_挿入長 = 140;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 順の向きの相手には、前の末尾と後の頭に + の印が付く
        /// </summary>
        [Fact]
        public void 順の向きの隣に印を付ける()
        {
            var l_ゲノム = Get_乱数配列(830, 1);
            var l_結果 = Get_結果([l_ゲノム[..400], l_ゲノム[430..]], l_ゲノム);
            Assert.Null(l_結果[0].A_前の隣);
            Assert.Equal((2, false), (l_結果[0].A_次の隣!.A_番号, l_結果[0].A_次の隣!.A_Is逆));
            Assert.Equal((1, false), (l_結果[1].A_前の隣!.A_番号, l_結果[1].A_前の隣!.A_Is逆));
            Assert.Null(l_結果[1].A_次の隣);
            Assert.Equal(l_結果[0].A_次の隣!.A_組数, l_結果[1].A_前の隣!.A_組数);
            Assert.EndsWith(FormattableString.Invariant($" next=2+ next_pairs={l_結果[0].A_次の隣!.A_組数}"), AssemblyApplication.Get_見出し(1, l_結果[0]), StringComparison.Ordinal);
            Assert.EndsWith(FormattableString.Invariant($" prev=1+ prev_pairs={l_結果[0].A_次の隣!.A_組数}"), AssemblyApplication.Get_見出し(2, l_結果[1]), StringComparison.Ordinal);
        }

        /// <summary>
        /// 逆相補で書かれた相手とは、どちらの側にも - の印が付く
        /// </summary>
        [Fact]
        public void 逆の向きの隣に印を付ける()
        {
            var l_ゲノム = Get_乱数配列(830, 2);
            var l_結果 = Get_結果([l_ゲノム[..400], Util.V_逆相補(l_ゲノム[430..])], l_ゲノム);
            Assert.Equal((2, true), (l_結果[0].A_次の隣!.A_番号, l_結果[0].A_次の隣!.A_Is逆));
            Assert.Equal((1, true), (l_結果[1].A_次の隣!.A_番号, l_結果[1].A_次の隣!.A_Is逆));
            Assert.Null(l_結果[0].A_前の隣);
            Assert.Null(l_結果[1].A_前の隣);
        }

        /// <summary>
        /// 番号は、間に短い配列があっても、書き出す並びの番号になる
        /// </summary>
        [Fact]
        public void 短い配列を挟んでも並びの番号を書く()
        {
            var l_ゲノム = Get_乱数配列(830, 3);
            var l_結果 = Get_結果([l_ゲノム[..400], Get_乱数配列(30, 9), l_ゲノム[430..]], l_ゲノム);
            Assert.Equal(3, l_結果[0].A_次の隣!.A_番号);
            Assert.Null(l_結果[1].A_前の隣 ?? l_結果[1].A_次の隣);
            Assert.Equal(1, l_結果[2].A_前の隣!.A_番号);
        }

        /// <summary>
        /// 相手が 2 つに割れる端と、両隣より深い反復の両側には付けない
        /// </summary>
        [Fact]
        public void 割れる端と深い反復の両側には付けない()
        {
            var l_甲 = Get_乱数配列(400, 4);
            string[] l_割れるゲノム群 = [l_甲 + Get_乱数配列(430, 5), l_甲 + Get_乱数配列(430, 6),];
            Assert.All(Get_結果([l_甲, l_割れるゲノム群[0][430..], l_割れるゲノム群[1][430..]], l_割れるゲノム群), static x => Assert.Null(x.A_前の隣 ?? x.A_次の隣));

            var l_ゲノム = Get_乱数配列(1_260, 7);
            Assert.All(Get_結果([l_ゲノム[..400], l_ゲノム[430..830], l_ゲノム[860..]], x => l_ゲノム[430..830].Contains(x, StringComparison.Ordinal) ? 200D : 100D, l_ゲノム), static x => Assert.Null(x.A_前の隣 ?? x.A_次の隣));
        }

        /// <summary>
        /// 断片の位置が 1 通りで深さが大きく違っても、アンプリコンなら付ける (そうでなければ付けない)
        /// </summary>
        /// <param name="p_Isアンプリコン">アンプリコンのデータか</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void アンプリコンでは位置の種類と深さを見ない(bool p_Isアンプリコン)
        {
            var l_ゲノム = Get_乱数配列(830, 8);
            // 配列の中に収まる断片 (挿入長を測る分) と、切れ目をまたぐ 1 通りの断片
            var l_対 = Enumerable.Range(0, 250).Select(x => Get_対(x)).Concat(Enumerable.Repeat(Get_対(345), 20));
            var l_結果 = NeighborMarker.Get_印を付けた配列群([new 形を決めた配列(l_ゲノム[..400], 配列の形.断片), new 形を決めた配列(l_ゲノム[430..], 配列の形.断片)], C_k長, [.. PairLinkJoiner.Get_頭の対群(l_対)], x => [.. x.Select(y => l_ゲノム.StartsWith(y, StringComparison.Ordinal) ? 1_000D : 100D)], p_Isアンプリコン);
            Assert.Equal(p_Isアンプリコン ? 20 : null, l_結果[0].A_次の隣?.A_組数);
            Assert.Equal(p_Isアンプリコン ? 20 : null, l_結果[1].A_前の隣?.A_組数);

            (string, string) Get_対(int p_位置)
            {
                return (l_ゲノム.Substring(p_位置, C_リード長), Util.V_逆相補(l_ゲノム.Substring(p_位置 + C_挿入長 - C_リード長, C_リード長)));
            }
        }

        /// <summary>
        /// 1 種類の塩基だけの配列を除いたら、隣の番号も詰める
        /// </summary>
        [Fact]
        public void 除いた後の並びに番号を合わせる()
        {
            var l_結果 = HomopolymerFilter.Get_残した配列群([
                new 形を決めた配列("ACGTACGGTC", 配列の形.断片) { A_次の隣 = new 隣の印(3, false, 9) },
                new 形を決めた配列("AAAAAAAAAA", 配列の形.断片),
                new 形を決めた配列("CCGATTGCAT", 配列の形.断片) { A_前の隣 = new 隣の印(1, false, 9) },], 5);
            Assert.Equal(2, l_結果.Count);
            Assert.Equal(2, l_結果[0].A_次の隣!.A_番号);
            Assert.Equal(1, l_結果[1].A_前の隣!.A_番号);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// どの配列も同じ深さとして、印を付ける
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_ゲノム群">リード対を作るゲノム</param>
        /// <returns>印を付けた配列群</returns>
        private static List<形を決めた配列> Get_結果(string[] p_配列群, params string[] p_ゲノム群)
        {
            return Get_結果(p_配列群, static _ => 100D, p_ゲノム群);
        }

        /// <summary>
        /// 深さを決めて、印を付ける
        /// </summary>
        /// <param name="p_配列群">配列群</param>
        /// <param name="p_深さ">配列 → 深さ</param>
        /// <param name="p_ゲノム群">リード対を作るゲノム</param>
        /// <returns>印を付けた配列群</returns>
        private static List<形を決めた配列> Get_結果(string[] p_配列群, Func<string, double> p_深さ, params string[] p_ゲノム群)
        {
            var l_対 = p_ゲノム群.SelectMany(static x => Enumerable.Range(0, x.Length - C_挿入長 - 20).Select(y => (x.Substring(y, C_リード長), Util.V_逆相補(x.Substring(y + C_挿入長 + (y * 7 % 21) - C_リード長, C_リード長)))));
            return NeighborMarker.Get_印を付けた配列群([.. p_配列群.Select(static x => new 形を決めた配列(x, 配列の形.断片))], C_k長, [.. PairLinkJoiner.Get_頭の対群(l_対)], x => [.. x.Select(p_深さ)]);
        }

        /// <summary>
        /// 乱数の配列を作る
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
