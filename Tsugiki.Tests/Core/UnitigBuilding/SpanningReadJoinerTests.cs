using Tsugiki.Commons;
using Tsugiki.Cores.UnitigBuilding;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.UnitigBuilding
{
    /// <summary>
    /// SpanningReadJoiner (切れ目の両側を 1 本で含むリードで繋ぐ) のテスト
    /// </summary>
    public class SpanningReadJoinerTests
    {
        #region 定数

        /// <summary>
        /// k 長
        /// </summary>
        private const int C_k長 = 31;

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 50 塩基の反復で切れた 4 本を、またぐリードで正しい 2 本に繋ぐ (リードと unitig の向きによらない)
        /// </summary>
        /// <param name="p_Is逆のリード">リードを逆向きにするか</param>
        /// <param name="p_Is逆の配列">unitig の半分を逆向きにするか</param>
        [Theory]
        [InlineData(false, false)]
        [InlineData(true, false)]
        [InlineData(false, true)]
        [InlineData(true, true)]
        public void Get_繋いだunitig群_反復をまたいで繋ぐ(bool p_Is逆のリード, bool p_Is逆の配列)
        {
            var l_反復 = Get_乱数配列(50, 1);
            var (l_前1, l_後1, l_前2, l_後2) = (Get_乱数配列(300, 2), Get_乱数配列(300, 3), Get_乱数配列(300, 4), Get_乱数配列(300, 5));
            var (l_正解1, l_正解2) = (l_前1 + l_反復 + l_後1, l_前2 + l_反復 + l_後2);
            var l_リード群 = Get_リード群(l_正解1, 6).Concat(Get_リード群(l_正解2, 6)).Select(x => p_Is逆のリード ? Util.V_逆相補(x) : x);
            string[] l_unitig群 = [l_前1 + l_反復[..30], p_Is逆の配列 ? Util.V_逆相補(l_反復[20..] + l_後1) : l_反復[20..] + l_後1, l_前2 + l_反復[..30], l_反復[20..] + l_後2, l_反復,];
            var l_結果 = Get_結果(l_unitig群, l_リード群, out var l_繋いだ所);
            Assert.Equal(2, l_繋いだ所.Count);
            Assert.Equal(Get_正規(l_正解1, l_正解2), l_結果);
        }

        /// <summary>
        /// またぐリードが 5 本なら繋ぎ、4 本か、同じ位置のリードだけなら繋がない
        /// </summary>
        /// <param name="p_本数">またぐリードの数</param>
        /// <param name="p_ずれ">リードごとの始まりのずれ</param>
        /// <param name="p_繋ぐ数">繋ぐ所の数</param>
        [Theory]
        [InlineData(5, 3, 1)]
        [InlineData(4, 3, 0)]
        [InlineData(20, 0, 0)]
        public void Get_繋いだunitig群_リードの数と位置(int p_本数, int p_ずれ, int p_繋ぐ数)
        {
            var (l_前, l_後) = (Get_乱数配列(300, 11), Get_乱数配列(300, 12));
            var l_正解 = l_前 + Get_乱数配列(20, 13) + l_後;
            _ = Get_結果([l_前, l_後], Enumerable.Range(0, p_本数).Select(x => l_正解.Substring(230 + (x * p_ずれ), C_リード長)), out var l_繋いだ所);
            Assert.Equal(p_繋ぐ数, l_繋いだ所.Count);
        }

        /// <summary>
        /// 1 つの端から出るリードが 2 つの相手に割れるなら (潰れた反復の端)、どちらとも繋がない
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_相手が割れるなら繋がない()
        {
            var (l_前, l_後1, l_後2) = (Get_乱数配列(300, 21), Get_乱数配列(300, 22), Get_乱数配列(300, 23));
            _ = Get_結果([l_前, l_後1, l_後2], Get_リード群(l_前 + l_後1, 10).Concat(Get_リード群(l_前 + l_後2, 10)), out var l_繋いだ所);
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 端からどこにも着かずに抜けるリードが半分を超えるなら繋がない
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_着かないリードが多ければ繋がない()
        {
            var (l_前, l_後) = (Get_乱数配列(300, 24), Get_乱数配列(300, 25));
            _ = Get_結果([l_前, l_後], Get_リード群(l_前 + l_後, 10).Concat(Get_リード群(l_前 + Get_乱数配列(300, 26), 12)), out var l_繋いだ所);
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 着かないリードの続きの品質が低ければ読みの崩れとみて繋ぎ、品質の高いリードがそろって別の配列へ続くか、半分を超えるなら繋がない (リードの向きによらない)
        /// </summary>
        /// <param name="p_低い数">続きの品質が低い、着かないリードの、位置ごとの数</param>
        /// <param name="p_高い数">続きの品質が高い、着かないリードの、位置ごとの数</param>
        /// <param name="p_Is逆">リードを逆向きにするか</param>
        /// <param name="p_繋ぐ数">繋ぐ所の数</param>
        [Theory]
        [InlineData(12, 0, false, 1)]
        [InlineData(12, 0, true, 1)]
        [InlineData(0, 12, false, 0)]
        [InlineData(0, 12, true, 0)]
        [InlineData(12, 12, false, 0)]
        [InlineData(12, 4, true, 0)]
        public void Get_繋いだunitig群_読みの崩れたリードは数えない(int p_低い数, int p_高い数, bool p_Is逆, int p_繋ぐ数)
        {
            var (l_前, l_後) = (Get_乱数配列(300, 24), Get_乱数配列(300, 25));
            var l_着かない配列 = l_前 + Get_乱数配列(300, 26);
            var l_リード群 = Get_品質つき(l_前 + l_後, 10, 'I').Concat(Get_品質つき(l_着かない配列, p_低い数, '(')).Concat(Get_品質つき(l_着かない配列, p_高い数, 'I')).ToList();
            _ = Get_結果([l_前, l_後], [.. l_リード群.Select(static x => x.A_配列)], [.. l_リード群.Select(static x => x.A_クオリティ)], out var l_繋いだ所);
            Assert.Equal(p_繋ぐ数, l_繋いだ所.Count);

            // 300 塩基目までの品質は高く、その先を指定の品質にする
            IEnumerable<(string A_配列, string A_クオリティ)> Get_品質つき(string p_ゲノム, int p_数, char p_先の品質)
            {
                var l_品質 = new string('I', 300) + new string(p_先の品質, p_ゲノム.Length - 300);
                return Get_リード群(p_ゲノム, p_数).Zip(Get_リード群(l_品質, p_数)).Select(x => p_Is逆 ? (Util.V_逆相補(x.First), string.Concat(x.Second.Reverse())) : x);
            }
        }

        /// <summary>
        /// 読みの崩れたリードを除いて繋ぐ所の長さは、1 つの目印の組でなく、両側を含むリード全部で最も多い長さにする
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_崩れやすい所の長さは全部のリードで決める()
        {
            // 前の配列の端の手前に、リードごとに違う読み誤りを入れ、使える目印の組を分ける
            var (l_前, l_後) = (Get_乱数配列(299, 36) + "A", "C" + Get_乱数配列(299, 37));
            var l_多い = l_前 + new string('G', 12) + l_後;
            var l_少ない = l_前 + new string('G', 13) + l_後;
            var l_リード群 = Enumerable.Range(0, 6).Select(x => l_少ない.Substring(200 + x, C_リード長))
                .Concat(Enumerable.Range(0, 12).Select(x => V_変える(l_多い, 298 - (x * 2)).Substring(200 + (x % 6), C_リード長))).ToList();
            var l_崩れ群 = Enumerable.Range(0, 40).Select(x => l_前[(200 + (x % 6))..] + Get_乱数配列(C_リード長 - 100 + (x % 6), 200 + x)).ToList();
            var l_品質群 = l_リード群.Select(static x => new string('I', x.Length)).Concat(l_崩れ群.Select(static (_, x) => new string('I', 100 - (x % 6)) + new string('(', C_リード長 - 100 + (x % 6)))).ToList();
            var l_結果 = Get_結果([l_前, l_後], [.. l_リード群, .. l_崩れ群], l_品質群, out var l_繋いだ所);
            _ = Assert.Single(l_繋いだ所);
            Assert.Equal(l_多い.Length, l_結果[0].Length);

            static string V_変える(string p_配列, int p_位置)
            {
                return p_配列[..p_位置] + (p_配列[p_位置] == 'A' ? 'C' : 'A') + p_配列[(p_位置 + 1)..];
            }
        }

        /// <summary>
        /// 繋いだ配列と違う続きが、そろっていれば別の道とみ、ばらばらか、わずかな違いだけなら別の道とみない
        /// </summary>
        [Fact]
        public void Is別の道がある_そろった続きだけ()
        {
            var (l_繋いだ, l_別) = (Get_乱数配列(120, 31), Get_乱数配列(100, 32));
            Assert.True(SpanningReadJoiner.Is別の道がある([.. Enumerable.Repeat(l_別, 3)], l_繋いだ));
            Assert.False(SpanningReadJoiner.Is別の道がある([.. Enumerable.Repeat(l_別, 2)], l_繋いだ));
            Assert.False(SpanningReadJoiner.Is別の道がある([.. Enumerable.Range(40, 20).Select(static x => Get_乱数配列(100, x))], l_繋いだ));
            var l_1塩基違い = l_繋いだ[..50] + (l_繋いだ[50] == 'A' ? 'C' : 'A') + l_繋いだ[51..100];
            Assert.False(SpanningReadJoiner.Is別の道がある([.. Enumerable.Repeat(l_1塩基違い, 10)], l_繋いだ));

            // 同じ塩基の連続の数だけが違う続きは、読みの揺れなので別の道とみない (大きく違う続きと合わせても)
            var (l_左, l_右) = (Get_乱数配列(20, 33), Get_乱数配列(20, 34));
            Assert.False(SpanningReadJoiner.Is別の道がある([.. Enumerable.Repeat(l_左 + new string('G', 30) + l_右, 10)], l_左 + new string('G', 10) + l_右 + Get_乱数配列(60, 35)));

            // 3 本がそろっていても、違う続きの 1 割に届かなければ別の道とみない
            Assert.False(SpanningReadJoiner.Is別の道がある([.. Enumerable.Repeat(l_別, 3), .. Enumerable.Range(100, 40).Select(static x => Get_乱数配列(100, x))], l_繋いだ));
        }

        /// <summary>
        /// 相手の錨が端より手前で終わるときは、端に届かないリードも品質によらず数える (リードの外の品質を見に行かない)
        /// </summary>
        /// <param name="p_Is逆">リードを逆向きにするか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void Get_繋いだunitig群_相手の錨が端より手前(bool p_Is逆)
        {
            // 60 塩基の重なりの 5 番目だけが違う。多くのリードは違う塩基の側で、相手に着かない
            var (l_前, l_重なり, l_後) = (Get_乱数配列(300, 27), Get_乱数配列(60, 28), Get_乱数配列(300, 29));
            var l_違う重なり = l_重なり[..5] + (l_重なり[5] == 'A' ? 'C' : 'A') + l_重なり[6..];
            var l_リード群 = Get_リード群(l_前 + l_重なり + l_後, 10).Concat(Get_リード群(l_前 + l_違う重なり, 60)).Select(x => p_Is逆 ? Util.V_逆相補(x) : x).ToList();
            _ = Get_結果([l_前 + l_違う重なり, l_重なり + l_後], l_リード群, [.. l_リード群.Select(static x => new string('(', x.Length))], out var l_繋いだ所);
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 間の塩基が 4 割で違うなら株の混ざりとみて繋がず、1 割なら多数決の塩基で繋ぐ
        /// </summary>
        /// <param name="p_違う数">違う塩基のリードの、位置ごとの数 (全部で 10)</param>
        /// <param name="p_繋ぐ数">繋ぐ所の数</param>
        [Theory]
        [InlineData(1, 1)]
        [InlineData(4, 0)]
        public void Get_繋いだunitig群_間の塩基が割れる(int p_違う数, int p_繋ぐ数)
        {
            var (l_前, l_後, l_間) = (Get_乱数配列(300, 31), Get_乱数配列(300, 32), Get_乱数配列(20, 33));
            var l_違う間 = l_間[..10] + (l_間[10] == 'A' ? 'C' : 'A') + l_間[11..];
            var l_結果 = Get_結果([l_前, l_後], Get_リード群(l_前 + l_間 + l_後, 10 - p_違う数).Concat(Get_リード群(l_前 + l_違う間 + l_後, p_違う数)), out var l_繋いだ所);
            Assert.Equal(p_繋ぐ数, l_繋いだ所.Count);
            if (p_繋ぐ数 > 0)
            {
                Assert.Equal(Get_正規(l_前 + l_間 + l_後), l_結果);
            }
        }

        /// <summary>
        /// 短い繰り返しの回数が割れるときは最も多い回数で繋ぎ、繰り返しでない長さの違いが割れるときは繋がない
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_長さの違い()
        {
            var (l_前, l_後) = (Get_乱数配列(300, 41) + "C", "G" + Get_乱数配列(300, 42));
            string Get_ゲノム(int p_回数) => l_前 + string.Concat(Enumerable.Repeat("AT", p_回数)) + l_後;
            var l_結果 = Get_結果([l_前, l_後], Get_リード群(Get_ゲノム(20), 5).Concat(Get_リード群(Get_ゲノム(19), 4)), out var l_繋いだ所);
            Assert.Single(l_繋いだ所);
            Assert.Equal(Get_正規(Get_ゲノム(20)), l_結果);

            var l_間 = Get_乱数配列(40, 43);
            _ = Get_結果([l_前, l_後], Get_リード群(l_前 + l_間 + l_後, 5).Concat(Get_リード群(l_前 + l_間[..15] + l_間[23..] + l_後, 4)), out l_繋いだ所);
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 1,000 塩基に届かない配列の両端は繋がない (環にしない)
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_短い配列の両端は繋がない()
        {
            var l_配列 = Get_乱数配列(400, 51);
            var l_別の配列 = Get_乱数配列(400, 52);
            _ = Get_結果([l_配列, l_別の配列], Get_リード群(l_配列[200..] + Get_乱数配列(10, 53) + l_配列[..200], 10), out var l_繋いだ所);
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 1,000 塩基以上の配列の両端を含むリードがそろえば、1 周と、頭と同じ k-1 塩基の環に閉じる (リードと配列の向き、ほかの配列の有無によらない)
        /// </summary>
        /// <param name="p_間の長さ">端の間の塩基数 (負なら両端の重なり)</param>
        /// <param name="p_Is逆のリード">リードを逆向きにするか</param>
        /// <param name="p_Is逆の配列">配列を逆向きにするか</param>
        /// <param name="p_Isほかの配列">ほかの長い配列もあるか</param>
        [Theory]
        [InlineData(12, false, false, false)]
        [InlineData(12, true, false, true)]
        [InlineData(12, false, true, true)]
        [InlineData(0, false, false, false)]
        [InlineData(-10, false, false, false)]
        [InlineData(-10, true, true, true)]
        public void Get_繋いだunitig群_長い配列の両端は環に閉じる(int p_間の長さ, bool p_Is逆のリード, bool p_Is逆の配列, bool p_Isほかの配列)
        {
            // 1 周 1,212 塩基の環を、間の分だけ欠けた (か、重なった) 線状の配列にする
            var l_一周 = Get_乱数配列(1_212, 54);
            var l_二周 = l_一周 + l_一周;
            var l_配列 = l_二周[..(l_一周.Length - p_間の長さ)];
            var l_リード群 = Get_リード群(l_二周[..(l_一周.Length + C_リード長)], 3).Select(x => p_Is逆のリード ? Util.V_逆相補(x) : x);
            List<string> l_unitig群 = [p_Is逆の配列 ? Util.V_逆相補(l_配列) : l_配列];
            if (p_Isほかの配列)
            {
                l_unitig群.Add(Get_乱数配列(400, 55));
            }

            var l_結果 = Get_結果(l_unitig群, l_リード群, out var l_繋いだ所);

            _ = Assert.Single(l_繋いだ所);
            Assert.Equal(l_unitig群.Count, l_結果.Count);
            var l_環 = Assert.Single(l_結果, static x => CircularGenomeResolver.Is環に閉じる(x, C_k長));
            Assert.Equal(l_一周.Length + C_k長 - 1, l_環.Length);
            Assert.Equal(UnitigBuilder.Get_正規回転(l_一周 + l_一周[..(C_k長 - 1)], C_k長), UnitigBuilder.Get_正規回転(l_環, C_k長));
        }

        /// <summary>
        /// 長い配列でも、別の配列へ続くリードの方が多ければ環に閉じない
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_着かないリードが多い両端は閉じない()
        {
            var l_配列 = Get_乱数配列(1_200, 56);
            var l_結ぶリード群 = Get_リード群(l_配列[900..] + Get_乱数配列(12, 57) + l_配列[..300], 2);
            var l_ほかへ続くリード群 = Get_リード群(l_配列[900..] + Get_乱数配列(300, 58), 5);
            Assert.Equal([UnitigBuilder.Get_正規向き(l_配列)], Get_結果([UnitigBuilder.Get_正規向き(l_配列)], l_結ぶリード群.Concat(l_ほかへ続くリード群), out var l_繋いだ所));
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 端の数塩基がリードと違っていても、手前の錨で繋ぎ、間はリードの塩基になる
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_端の塩基が違っていても繋ぐ()
        {
            var (l_前, l_後) = (Get_乱数配列(300, 61), Get_乱数配列(300, 62));
            var l_違う端 = l_前[..^1] + (l_前[^1] == 'A' ? 'C' : 'A');
            var l_結果 = Get_結果([l_違う端, l_後], Get_リード群(l_前 + l_後, 10), out var l_繋いだ所);
            Assert.Single(l_繋いだ所);
            Assert.Equal(Get_正規(l_前 + l_後), l_結果);
        }

        /// <summary>
        /// 端の近くの配列の写しが短い unitig にもあれば、そこは錨にしない (写しに当たったリードを、切れ目をまたぐリードと取り違えない)
        /// </summary>
        /// <param name="p_Is写しもある">写しを持つ短い unitig があるか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void Get_繋いだunitig群_短い写しのある配列は錨にしない(bool p_Is写しもある)
        {
            // 前の配列の端の 40 塩基は、別の所 (短い unitig) にもある。リードはどれも別の所の写しから後の配列へ続くもので、前の配列の本体は含まない
            var l_写し = Get_乱数配列(40, 82);
            var (l_前, l_後, l_間) = (Get_乱数配列(300, 81) + l_写し, Get_乱数配列(300, 83), Get_乱数配列(20, 84));
            string[] l_unitig群 = p_Is写しもある ? [l_前, l_後, Get_乱数配列(20, 85) + l_写し] : [l_前, l_後];
            _ = Get_結果(l_unitig群, Enumerable.Range(0, 10).Select(x => Get_乱数配列(20, 85)[x..] + l_写し + l_間 + l_後[..60]), out var l_繋いだ所);
            Assert.Equal(p_Is写しもある ? 0 : 1, l_繋いだ所.Count);
        }

        /// <summary>
        /// 端の内側に 1 塩基違いで収まる短い unitig (同じ所の少数派) があっても、錨は使える
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_同じ所の少数派は写しとみない()
        {
            var (l_前, l_後) = (Get_乱数配列(300, 95), Get_乱数配列(300, 96));
            var l_少数派 = l_前[180..270] + (l_前[270] == 'A' ? 'C' : 'A') + l_前[271..];
            _ = Get_結果([l_前, l_後, l_少数派], Get_リード群(l_前 + l_後, 10), out var l_繋いだ所);
            Assert.Single(l_繋いだ所);
        }

        /// <summary>
        /// 同じ所の写しは、丸ごと収まって違いが 5% までのもの
        /// </summary>
        [Fact]
        public void Is同じ所の写し_収まりと違い()
        {
            var l_長い = Get_乱数配列(300, 97);
            var l_短い = l_長い[100..200];
            Assert.True(SpanningReadJoiner.Is同じ所の写し(l_短い, l_長い, 100));
            Assert.False(SpanningReadJoiner.Is同じ所の写し(l_短い, l_長い, 101));
            Assert.False(SpanningReadJoiner.Is同じ所の写し(l_長い[250..] + "ACGT", l_長い, 250));
            Assert.False(SpanningReadJoiner.Is同じ所の写し(l_長い, l_長い, 0));
        }

        /// <summary>
        /// 続く unitig との重なり (k-1 塩基) は、写しとは数えない
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_続く配列との重なりは写しとみない()
        {
            var (l_前, l_後, l_間) = (Get_乱数配列(300, 87), Get_乱数配列(300, 88), Get_乱数配列(20, 89));
            var l_正解 = l_前 + l_間 + l_後;
            // 間は短い unitig が 3 つ続き、前の端の配列は 3 つ目の頭にも重なる
            string[] l_枝群 = [l_正解[(300 - C_k長 + 1)..305], l_正解[(305 - C_k長 + 1)..312], l_正解[(312 - C_k長 + 1)..(320 + C_k長 - 1)]];
            var l_結果 = Get_結果([l_前, l_後, .. l_枝群], Get_リード群(l_正解, 10), out var l_繋いだ所);
            Assert.Single(l_繋いだ所);
            Assert.Equal(Get_正規(l_正解), l_結果);
        }

        /// <summary>
        /// 間の長さが何通りにも割れれば、どれも 25% に届かなくても繋がない
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_長さが何通りにも割れるなら繋がない()
        {
            var (l_前, l_後, l_間) = (Get_乱数配列(300, 91), Get_乱数配列(300, 92), Get_乱数配列(60, 93));
            var l_リード群 = new[] { (60, 8), (45, 4), (30, 3), (15, 2), (5, 2), }.SelectMany(x => Get_リード群(l_前 + l_間[..x.Item1] + l_後, x.Item2));
            _ = Get_結果([l_前, l_後], l_リード群, out var l_繋いだ所);
            Assert.Empty(l_繋いだ所);
        }

        /// <summary>
        /// 間に N のあるリードが混ざっても (どちらの向きでも) 止まらず、ほかのリードの多数決で繋ぐ
        /// </summary>
        /// <param name="p_Is逆">リードを逆向きにするか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void Get_繋いだunitig群_間にNのあるリード(bool p_Is逆)
        {
            var (l_前, l_後, l_間) = (Get_乱数配列(300, 71), Get_乱数配列(300, 72), Get_乱数配列(20, 73));
            var l_リード群 = Get_リード群(l_前 + l_間 + l_後, 9).Concat(Get_リード群(l_前 + l_間[..10] + "N" + l_間[11..] + l_後, 1)).Select(x => p_Is逆 ? Util.V_逆相補_曖昧塩基あり(x) : x);
            var l_結果 = Get_結果([Util.V_逆相補(l_後), l_前], l_リード群, out var l_繋いだ所);
            Assert.Single(l_繋いだ所);
            Assert.Equal(Get_正規(l_前 + l_間 + l_後), l_結果);
        }

        /// <summary>
        /// 繰り返しの回数だけの違いを見分ける
        /// </summary>
        /// <param name="p_配列1">配列</param>
        /// <param name="p_配列2">配列</param>
        /// <param name="p_正解">繰り返しの違いか</param>
        [Theory]
        [InlineData("GCATATATATGC", "GCATATATATATGC", true)]
        [InlineData("GCAAAAAAAGC", "GCAAAAAAAAAGC", true)]
        [InlineData("GCATGC", "GCATCCTGC", false)]
        [InlineData("GCATGC", "GCATGC", false)]
        public void Is繰り返しの違い_回数だけの違い(string p_配列1, string p_配列2, bool p_正解)
        {
            Assert.Equal(p_正解, SpanningReadJoiner.Is繰り返しの違い(p_配列1, p_配列2));
            Assert.Equal(p_正解, SpanningReadJoiner.Is繰り返しの違い(p_配列2, p_配列1));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種を決めた乱数から塩基配列を作る
        /// </summary>
        private static string Get_乱数配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 10 塩基おきに始まるリードを、位置ごとに同じ数だけ作る
        /// </summary>
        private static IEnumerable<string> Get_リード群(string p_ゲノム, int p_数)
        {
            return Enumerable.Range(0, ((p_ゲノム.Length - C_リード長) / 10) + 1).SelectMany(x => Enumerable.Repeat(p_ゲノム.Substring(x * 10, C_リード長), p_数));
        }

        /// <summary>
        /// 向きと順をそろえた正解
        /// </summary>
        private static List<string> Get_正規(params string[] p_配列群)
        {
            return [.. p_配列群.Select(UnitigBuilder.Get_正規向き).Order(StringComparer.Ordinal)];
        }

        /// <summary>
        /// リードで繋いだ結果 (品質はどれも高い)
        /// </summary>
        private static List<string> Get_結果(IReadOnlyList<string> p_unitig群, IEnumerable<string> p_リード群, out List<string> p_繋いだ所)
        {
            var l_リード群 = p_リード群.ToList();
            return Get_結果(p_unitig群, l_リード群, [.. l_リード群.Select(static x => new string('I', x.Length))], out p_繋いだ所);
        }

        /// <summary>
        /// 品質つきのリードで繋いだ結果
        /// </summary>
        private static List<string> Get_結果(IReadOnlyList<string> p_unitig群, List<string> p_リード群, List<string> p_クオリティ群, out List<string> p_繋いだ所)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            return SpanningReadJoiner.Get_繋いだunitig群(p_unitig群, C_k長, p_リード群, () => p_リード群.Zip(p_クオリティ群, static (x, y) => (x, y, 33)), out p_繋いだ所);
        }

        #endregion
    }
}
