using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// PairLinkJoiner (リード対で隣が決まる unitig を、ただ 1 つの道で繋ぐ) のテスト
    /// </summary>
    public class PairLinkJoinerTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 21;

        /// <summary>
        /// リードの長さ (反復を固有の配列ごと含めない長さ)
        /// </summary>
        private const int C_リード長 = 38;

        /// <summary>
        /// 挿入長 (位置ごとに 0〜20 塩基ずつ変える)
        /// </summary>
        private const int C_挿入長 = 140;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 2 か所にある反復で道が分かれていても、対で決まる相手とだけ繋ぐ
        /// </summary>
        [Fact]
        public void 反復を挟んで対で決まる相手と繋ぐ()
        {
            var (l_甲, l_乙, l_反復) = (Get_乱数配列(400, 1), Get_乱数配列(400, 2), Get_乱数配列(30, 3));
            var (l_丙, l_丁) = (Get_乱数配列(400, 4), Get_乱数配列(400, 5));
            string[] l_ゲノム群 = [l_甲 + l_反復 + l_乙, l_丙 + l_反復 + l_丁,];
            var l_結果 = Get_繋いだ結果([.. Get_両側(l_ゲノム群[0], 400, 430), .. Get_両側(l_ゲノム群[1], 400, 430), l_反復,], Get_対(l_ゲノム群), null, out var l_所);
            Assert.Equal(l_ゲノム群.Select(UnitigBuilder.Get_正規向き).Order(StringComparer.Ordinal), l_結果);
            Assert.Equal(2, l_所.Count);
            Assert.All(l_所, x => Assert.Contains(l_ゲノム群, y => y.Contains(x, StringComparison.Ordinal) || Util.V_逆相補(y).Contains(x, StringComparison.Ordinal)));
        }

        /// <summary>
        /// 3 本以上続くときは、入力の向きがばらばらでも 1 本に繋ぐ
        /// </summary>
        [Fact]
        public void 続く配列をまとめて1本に繋ぐ()
        {
            var l_ゲノム = Get_乱数配列(400, 11) + Get_乱数配列(30, 3) + Get_乱数配列(300, 12) + Get_乱数配列(25, 13) + Get_乱数配列(400, 14);
            string[] l_unitig群 = [l_ゲノム[..420], Util.V_逆相補(l_ゲノム[410..750]), l_ゲノム[735..], l_ゲノム[400..430], Util.V_逆相補(l_ゲノム[730..755]),];
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム), null, out _)));
        }

        /// <summary>
        /// 片方の端の対が 2 つの相手に割れるときは繋がない
        /// </summary>
        [Fact]
        public void 相手が割れるときは繋がない()
        {
            var (l_甲, l_反復) = (Get_乱数配列(400, 1), Get_乱数配列(30, 3));
            string[] l_ゲノム群 = [l_甲 + l_反復 + Get_乱数配列(400, 2), l_甲 + l_反復 + Get_乱数配列(400, 5),];
            string[] l_unitig群 = [l_ゲノム群[0][..420], l_ゲノム群[0][410..], l_ゲノム群[1][410..], l_反復,];
            Assert.Equal(l_unitig群, Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム群), null, out var l_所));
            Assert.Empty(l_所);
        }

        /// <summary>
        /// 縦の繰り返しで、長さの違う道が挿入長の中に 2 本以上あるときは繋がない
        /// </summary>
        [Fact]
        public void 長さの違う道があるときは繋がない()
        {
            var (l_甲, l_乙, l_単位) = (Get_乱数配列(400, 1), Get_乱数配列(400, 2), Get_乱数配列(25, 3));
            var l_ゲノム = l_甲 + l_単位 + l_単位 + l_乙;
            // 繰り返しの単位は、k-1 塩基の重なりで自分の頭へ戻る 1 本になる
            string[] l_unitig群 = [l_ゲノム[..420], l_ゲノム[430..], l_単位 + l_単位[..20],];
            Assert.Equal(l_unitig群, Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム), null, out _));
        }

        /// <summary>
        /// 縦の繰り返しで道が割れていても、長い k-mer がリードにそろう道が 1 本だけなら繋ぐ。別の回数の道もリードにあるか、支えが薄ければ繋がない
        /// </summary>
        /// <param name="p_Is別の道">真なら、繰り返しの回数の違うゲノムも混ぜる</param>
        /// <param name="p_間隔">対を取る間隔 (塩基)</param>
        /// <param name="p_Is繋ぐ">繋ぐか</param>
        [Theory]
        [InlineData(false, 1, true)]
        [InlineData(true, 1, false)]
        [InlineData(false, 14, false)]
        public void 割れた道は長いkmerのそろう道が1本だけなら繋ぐ(bool p_Is別の道, int p_間隔, bool p_Is繋ぐ)
        {
            var (l_甲, l_乙, l_反復, l_間) = (Get_乱数配列(400, 1), Get_乱数配列(400, 2), Get_乱数配列(25, 3), Get_乱数配列(12, 4));
            var l_ゲノム = l_甲 + l_反復 + l_間 + l_反復 + l_乙;
            // 挿入長を測るための、関わりのないゲノム
            var l_別 = Get_乱数配列(900, 5);
            string[] l_unitig群 = [l_甲 + l_反復[..20], l_反復[5..] + l_乙, l_反復, l_反復[5..] + l_間 + l_反復[..20], l_別,];
            var l_対群 = Get_対(l_ゲノム, p_間隔).Concat(Get_対(l_別, 1)).Concat(p_Is別の道 ? Get_対(l_甲 + l_反復 + l_乙, 1) : []).ToList();
            var l_結果 = Get_繋いだ結果(l_unitig群, l_対群, null, out var l_所);
            Assert.Equal(p_Is繋ぐ, l_結果.Contains(UnitigBuilder.Get_正規向き(l_ゲノム)));
            Assert.Equal(p_Is繋ぐ ? 1 : 0, l_所.Count);

            static IEnumerable<(string A_順リード, string A_逆リード)> Get_対(string p_ゲノム, int p_間隔)
            {
                return Enumerable.Range(0, p_ゲノム.Length - 220).Where(x => x % p_間隔 == 0).Select(x => (p_ゲノム.Substring(x, 100), Util.V_逆相補(p_ゲノム.Substring(x + 100 + (x * 7 % 21), 100))));
            }
        }

        /// <summary>
        /// 断片より短い配列を挟み、それを飛び越す対が多くても、間の配列も含めて順に繋ぐ
        /// </summary>
        [Fact]
        public void 短い配列を飛び越す対があっても順に繋ぐ()
        {
            var (l_甲, l_乙, l_単位) = (Get_乱数配列(400, 1), Get_乱数配列(400, 2), Get_乱数配列(60, 3));
            // 間の配列の頭と末尾が同じ 20 塩基なので、グラフには間を飛ばす道もある
            var l_間 = l_単位 + l_単位[..20];
            var l_ゲノム = l_甲 + l_間 + l_乙;
            string[] l_unitig群 = [l_甲 + l_単位[..20], l_単位[..20] + l_乙, l_間,];
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム), null, out _)));
        }

        /// <summary>
        /// 3k 塩基以上の配列を通る道もあるときは、それを飛び越す道で繋がない
        /// </summary>
        [Fact]
        public void 長い配列を飛び越す道では繋がない()
        {
            var (l_甲, l_乙, l_単位) = (Get_乱数配列(400, 1), Get_乱数配列(400, 2), Get_乱数配列(80, 3));
            // 単位が 2 回続くので、間の配列は 2 つの単位の頭どうしを結ぶ。目印がどれも 2 回ずつ出るよう、別の所にも写しを置く
            var l_間 = l_単位 + l_単位[..20];
            string[] l_unitig群 = [l_甲 + l_単位[..20], l_単位[..20] + l_乙, l_間, Get_乱数配列(100, 6) + l_間[1..^1] + Get_乱数配列(100, 7),];
            Assert.Equal(l_unitig群, Get_繋いだ結果(l_unitig群, Get_対(l_甲 + l_単位 + l_単位[..20] + l_乙), null, out _));
        }

        /// <summary>
        /// k-mer の繋がりに道がなくても、近くのリードの k-mer で 1 本に決まれば繋ぐ。読む数が下限に届かなければ繋がない
        /// </summary>
        /// <param name="p_Is浅い">真なら、間を読む対を 1 組だけにする</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void グラフに道がなければ近くのリードで繋ぐ(bool p_Is浅い)
        {
            var l_ゲノム = Get_乱数配列(900, 21);
            string[] l_unitig群 = [l_ゲノム[..440], l_ゲノム[450..],];
            // 浅いときは、440〜450 にかかるリードを持つ対を除いてから 1 組だけ戻す
            List<(string A_順リード, string A_逆リード)> l_対群 = [.. Get_対(l_ゲノム), (l_ゲノム[330..350] + "N" + l_ゲノム[351..368], Util.V_逆相補(l_ゲノム[430..468])), (l_ゲノム[340..378], Util.V_逆相補(l_ゲノム[461..478]) + "N" + Util.V_逆相補(l_ゲノム[440..460])),];
            if (p_Is浅い)
            {
                var l_間 = l_ゲノム[438..452];
                l_対群 = [.. l_対群.Where(x => !x.A_順リード.Contains(l_間[..8], StringComparison.Ordinal) && !x.A_逆リード.Contains(Util.V_逆相補(l_間[..8]), StringComparison.Ordinal)), (l_ゲノム[425..463], Util.V_逆相補(l_ゲノム[527..565])),];
            }

            var l_結果 = Get_繋いだ結果(l_unitig群, l_対群, null, out _);
            Assert.Equal(p_Is浅い ? l_unitig群 : [UnitigBuilder.Get_正規向き(l_ゲノム)], l_結果);
        }

        /// <summary>
        /// 両隣より深い配列 (末端反復) は、両側とも相手が決まっても、どちらも繋がない。深さが同じなら両方繋ぐ
        /// </summary>
        /// <param name="p_真ん中の深さ">真ん中の配列の深さ (両隣は 100)</param>
        /// <param name="p_本数">繋いだ後の本数</param>
        [Theory]
        [InlineData(200, 3)]
        [InlineData(100, 1)]
        public void 両隣より深い配列の両側は繋がない(double p_真ん中の深さ, int p_本数)
        {
            var l_ゲノム = Get_乱数配列(1_200, 31);
            string[] l_unitig群 = [l_ゲノム[..420], l_ゲノム[400..820], l_ゲノム[800..],];
            Assert.Equal(p_本数, Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム), x => l_unitig群[1].Contains(x, StringComparison.Ordinal) ? p_真ん中の深さ : 100D, out _).Count);
        }

        /// <summary>
        /// 深さが 5 倍を超えて違う配列どうし (株や試料の違い) は繋がない
        /// </summary>
        /// <param name="p_深さ">片方の配列の深さ (もう片方は 100)</param>
        /// <param name="p_本数">繋いだ後の本数</param>
        [Theory]
        [InlineData(19, 2)]
        [InlineData(21, 1)]
        public void 深さが大きく違えば繋がない(double p_深さ, int p_本数)
        {
            var l_ゲノム = Get_乱数配列(800, 41);
            string[] l_unitig群 = [l_ゲノム[..420], l_ゲノム[400..],];
            Assert.Equal(p_本数, Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム), x => l_unitig群[0].Contains(x, StringComparison.Ordinal) ? p_深さ : 100D, out _).Count);
        }

        /// <summary>
        /// 端どうしが順に結ばれて輪になるときは、1 か所を残して 1 本の線にする
        /// </summary>
        [Fact]
        public void 輪になる最後の1か所は繋がない()
        {
            var l_輪 = Get_乱数配列(1_200, 51);
            var l_二周 = l_輪 + l_輪;
            string[] l_unitig群 = [l_二周[..620], l_二周[600..1_220],];
            Assert.Equal(1_220, Assert.Single(Get_繋いだ結果(l_unitig群, Get_対(l_二周[..1_500]), null, out _)).Length);
        }

        /// <summary>
        /// 3k 塩基以上の反復でも、入口と出口の組が対で決まれば、写しごとに通す。使い切った反復は残らない
        /// </summary>
        /// <param name="p_反復長">反復の長さ (挿入長は 140〜160)</param>
        /// <param name="p_Is通す">通すか (挿入長より長ければ通さない)</param>
        [Theory]
        [InlineData(80, true)]
        [InlineData(200, false)]
        public void 長い反復は入口と出口の組が決まれば写しごとに通す(int p_反復長, bool p_Is通す)
        {
            var l_反復 = Get_乱数配列(p_反復長, 3);
            string[] l_ゲノム群 = [Get_乱数配列(400, 1) + l_反復 + Get_乱数配列(400, 2), Get_乱数配列(400, 4) + l_反復 + Get_乱数配列(400, 5),];
            string[] l_unitig群 = [.. Get_両側(l_ゲノム群[0], 400, 400 + p_反復長), .. Get_両側(l_ゲノム群[1], 400, 400 + p_反復長), Util.V_逆相補(l_反復),];
            var l_結果 = Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム群), null, out var l_所);
            Assert.Equal(p_Is通す ? l_ゲノム群.Select(UnitigBuilder.Get_正規向き).Order(StringComparer.Ordinal) : l_unitig群, l_結果);
            Assert.Equal(p_Is通す ? 2 : 0, l_所.Count);
        }

        /// <summary>
        /// 同じ配列が反復の出口にも入口にもなるときは、全部が 1 本に続く
        /// </summary>
        [Fact]
        public void 反復に挟まれた配列は両側とも通す()
        {
            var l_反復 = Get_乱数配列(80, 3);
            var l_ゲノム = Get_乱数配列(400, 1) + l_反復 + Get_乱数配列(400, 2) + l_反復 + Get_乱数配列(400, 4);
            string[] l_unitig群 = [l_ゲノム[..420], Util.V_逆相補(l_ゲノム[460..900]), l_ゲノム[940..], l_反復,];
            Assert.Equal(UnitigBuilder.Get_正規向き(l_ゲノム), Assert.Single(Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム), null, out _)));
        }

        /// <summary>
        /// 同じ反復に挟まれた配列は、両端どうしを結ぶ対が相手への対より十分少なければ、外の相手と繋ぐ。別の配列へ渡る対は、同じ少なさでも相手が割れるとみる
        /// </summary>
        /// <param name="p_縦の写し">真ん中の配列が縦に 2 つ並ぶ写しの、対の重ね数 (本道は 3)</param>
        /// <param name="p_別の相手">真ん中の配列から別の配列へ続く写しの、対の重ね数</param>
        /// <param name="p_Is繋ぐ">繋ぐか</param>
        [Theory]
        [InlineData(1, 0, true)]
        [InlineData(3, 0, false)]
        [InlineData(0, 1, false)]
        public void 両端どうしを結ぶ対は少なければ別の相手に数えない(int p_縦の写し, int p_別の相手, bool p_Is繋ぐ)
        {
            var (l_反復, l_中) = (Get_乱数配列(30, 3), Get_乱数配列(400, 2));
            var l_ゲノム = Get_乱数配列(400, 1) + l_反復 + l_中 + l_反復 + Get_乱数配列(400, 4);
            var l_別 = Get_乱数配列(400, 5);
            string[] l_unitig群 = [l_ゲノム[..420], l_ゲノム[410..850], l_ゲノム[840..], l_反復[10..] + l_別, l_反復,];
            var l_対群 = Get_対([.. Enumerable.Repeat(l_ゲノム, 3), .. Enumerable.Repeat(l_中[200..] + l_反復 + l_中[..200], p_縦の写し), .. Enumerable.Repeat(l_中[200..] + l_反復 + l_別, p_別の相手),]);
            var l_結果 = Get_繋いだ結果(l_unitig群, l_対群, null, out var l_所);
            Assert.Equal(p_Is繋ぐ, l_結果.Contains(UnitigBuilder.Get_正規向き(l_ゲノム)));
            Assert.Equal(p_Is繋ぐ ? 2 : p_別の相手 > 0 ? 1 : 0, l_所.Count);
        }

        /// <summary>
        /// 対が割れるか、片方の組しか決まらない反復には触らない
        /// </summary>
        /// <param name="p_Is割れる">真なら入口と出口の組み合わせが 4 通りともある。偽なら片方の組の対がない</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 長い反復の組がそろって決まらなければ通さない(bool p_Is割れる)
        {
            var l_反復 = Get_乱数配列(80, 3);
            var (l_甲, l_乙, l_丙, l_丁) = (Get_乱数配列(400, 1), Get_乱数配列(400, 2), Get_乱数配列(400, 4), Get_乱数配列(400, 5));
            string[] l_ゲノム群 = [l_甲 + l_反復 + l_乙, l_丙 + l_反復 + l_丁,];
            string[] l_unitig群 = [.. Get_両側(l_ゲノム群[0], 400, 480), .. Get_両側(l_ゲノム群[1], 400, 480), l_反復,];
            var l_対群 = p_Is割れる ? Get_対([.. l_ゲノム群, l_甲 + l_反復 + l_丁, l_丙 + l_反復 + l_乙,]) : Get_対(l_ゲノム群[0], l_丙 + l_反復, l_反復 + l_丁);
            Assert.Equal(l_unitig群, Get_繋いだ結果(l_unitig群, l_対群, null, out var l_所));
            Assert.Empty(l_所);
        }

        /// <summary>
        /// 片方の組だけが深さの決まりで外れるなら、もう片方も繋がない
        /// </summary>
        [Fact]
        public void 片方の組の深さが合わない長い反復は通さない()
        {
            var l_反復 = Get_乱数配列(80, 3);
            string[] l_ゲノム群 = [Get_乱数配列(400, 1) + l_反復 + Get_乱数配列(400, 2), Get_乱数配列(400, 4) + l_反復 + Get_乱数配列(400, 5),];
            string[] l_unitig群 = [.. Get_両側(l_ゲノム群[0], 400, 480), .. Get_両側(l_ゲノム群[1], 400, 480), l_反復,];
            Assert.Equal(l_unitig群, Get_繋いだ結果(l_unitig群, Get_対(l_ゲノム群), x => l_unitig群[3].Contains(x, StringComparison.Ordinal) ? 10D : 100D, out var l_所));
            Assert.Empty(l_所);
        }

        /// <summary>
        /// 含まれる短い配列は、1 つずつ文字列で探したときと同じものになる (長さはばらばらで、頭が同じものも混ぜる)
        /// </summary>
        [Fact]
        public void 含まれる配列は1つずつ探した結果と同じ()
        {
            string[] l_長い群 = [.. Enumerable.Range(0, 5).Select(static x => Get_乱数配列(700, 900 + x))];
            var l_乱数 = new Random(910);
            List<string> l_短い群 = [.. Enumerable.Range(0, 200).Select(_ => l_長い群[l_乱数.Next(5)].Substring(l_乱数.Next(600), l_乱数.Next(8, 100)))];
            // 末尾の 1 塩基だけ違うものと、どこにもない配列
            l_短い群.AddRange(l_短い群.Take(100).Select(static x => x[..^1] + (x[^1] == 'A' ? 'C' : 'A')).ToList());
            l_短い群.AddRange(Enumerable.Range(0, 50).Select(static x => Get_乱数配列(60, 920 + x)));
            l_短い群.Add(l_長い群[0][^30..]);
            var l_正解 = l_短い群.Where(x => l_長い群.Any(y => y.Contains(x, StringComparison.Ordinal))).ToHashSet();
            Assert.InRange(l_正解.Count, 150, 330);
            Assert.True(l_正解.SetEquals(PairLinkJoiner.Get_含まれる配列群(l_短い群, l_長い群)));
            Assert.Empty(PairLinkJoiner.Get_含まれる配列群([], l_長い群));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 反復の両側の配列を、反復の端と k-1 塩基ずつ重ねて切り出す
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_始まり">反復の始まり</param>
        /// <param name="p_終わり">反復の終わり</param>
        /// <returns>左右の配列</returns>
        private static string[] Get_両側(string p_ゲノム, int p_始まり, int p_終わり)
        {
            return [p_ゲノム[..(p_始まり + C_k長 - 1)], p_ゲノム[(p_終わり - C_k長 + 1)..],];
        }

        /// <summary>
        /// 1 塩基ずつずらした対を作る (反復を丸ごと含むリードもあるが、またぐ対も必ずある)
        /// </summary>
        /// <param name="p_ゲノム群">ゲノム</param>
        /// <returns>リード対</returns>
        private static List<(string A_順リード, string A_逆リード)> Get_対(params string[] p_ゲノム群)
        {
            return [.. p_ゲノム群.SelectMany(static x => Enumerable.Range(0, x.Length - C_挿入長 - 20).Select(y => (x.Substring(y, C_リード長), Util.V_逆相補(x.Substring(y + C_挿入長 + (y * 7 % 21) - C_リード長, C_リード長)))))];
        }

        /// <summary>
        /// 繋いだ結果
        /// </summary>
        /// <param name="p_unitig群">unitig 群</param>
        /// <param name="p_対">リード対</param>
        /// <param name="p_深さ">配列の深さ (null ならどれも 100)</param>
        /// <param name="p_所">繋いだ所</param>
        /// <returns>unitig 群</returns>
        private static List<string> Get_繋いだ結果(string[] p_unitig群, List<(string A_順リード, string A_逆リード)> p_対, Func<string, double>? p_深さ, out List<string> p_所)
        {
            return PairLinkJoiner.Get_繋いだunitig群(p_unitig群, C_k長, () => p_対, x => [.. x.Select(y => p_深さ?.Invoke(y) ?? 100D)], out p_所);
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
