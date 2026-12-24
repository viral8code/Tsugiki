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
        /// 同じ配列の両端は繋がない (環にしない)
        /// </summary>
        [Fact]
        public void Get_繋いだunitig群_同じ配列の両端は繋がない()
        {
            var l_配列 = Get_乱数配列(400, 51);
            var l_別の配列 = Get_乱数配列(400, 52);
            _ = Get_結果([l_配列, l_別の配列], Get_リード群(l_配列[200..] + Get_乱数配列(10, 53) + l_配列[..200], 10), out var l_繋いだ所);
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
        /// リードで繋いだ結果
        /// </summary>
        private static List<string> Get_結果(IReadOnlyList<string> p_unitig群, IEnumerable<string> p_リード群, out List<string> p_繋いだ所)
        {
            ConfigurationManager.A_実行時引数 = new Parameters
            {
                A_k長 = C_k長,
                A_スレッド数 = 1
            };
            return SpanningReadJoiner.Get_繋いだunitig群(p_unitig群, C_k長, p_リード群, out p_繋いだ所);
        }

        #endregion
    }
}
