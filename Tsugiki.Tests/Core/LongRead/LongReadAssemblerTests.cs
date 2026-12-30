using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Tsugiki.Cores.LongRead;
using Tsugiki.Models.UnitigBuilding;

namespace Tsugiki.Tests.Core.LongRead
{
    /// <summary>
    /// 長いリードの経路のテスト (誤りを混ぜた模擬のリードで組み立てる)
    /// </summary>
    public class LongReadAssemblerTests
    {
        #region 定数

        /// <summary>
        /// 模擬のゲノムの長さ
        /// </summary>
        private const int C_ゲノムの長さ = 12000;

        /// <summary>
        /// 模擬のリードの本数
        /// </summary>
        private const int C_本数 = 300;

        /// <summary>
        /// 模擬の誤り率 (置換・挿入・欠失を 1/3 ずつ)
        /// </summary>
        private const double C_誤り率 = 0.03D;

        #endregion

        #region 公開メソッド

        [Fact]
        public void 環状のゲノムは継ぎ目を余らせずに1本の環になる()
        {
            var l_ゲノム = Get_乱数の配列(C_ゲノムの長さ, 1);
            var l_乱数 = new Random(2);
            List<byte[]> l_リード群 = [];
            for (var l_番 = 0; l_番 < C_本数; l_番++)
            {
                var l_始まり = l_乱数.Next(l_ゲノム.Length);
                var l_長さ = l_乱数.Next(2000, 6000);
                var l_二周 = l_ゲノム + l_ゲノム;
                l_リード群.Add(Get_リード(l_二周.Substring(l_始まり, l_長さ), l_乱数));
            }

            var l_結果 = LongReadAssembler.Get_配列群(new LongReadSet(l_リード群, 2));

            var l_配列 = Assert.Single(l_結果);
            Assert.Equal(配列の形.環状, l_配列.A_形);
            Assert.Equal(C_ゲノムの長さ, l_配列.A_配列.Length);
            Assert.True(Is回転で一致(l_ゲノム, l_配列.A_配列));
        }

        [Fact]
        public void 端の決まった線状のゲノムは端から端までの1本になる()
        {
            var l_ゲノム = Get_乱数の配列(C_ゲノムの長さ, 3);
            var l_乱数 = new Random(4);
            List<byte[]> l_リード群 = [];
            for (var l_番 = 0; l_番 < C_本数; l_番++)
            {
                // 分子の端から読み始めるリード (左端か右端) と、途中で切れた分子のリードを混ぜる
                var l_長さ = l_乱数.Next(2000, 6000);
                var l_始まり = (l_番 % 4) switch
                {
                    0 => 0,
                    1 => l_ゲノム.Length - l_長さ,
                    _ => l_乱数.Next(l_ゲノム.Length - l_長さ),
                };
                var l_片 = l_ゲノム.Substring(l_始まり, l_長さ);
                l_リード群.Add(Get_リード(l_番 % 4 == 1 ? Get_逆相補(l_片) : l_番 % 4 == 0 ? l_片 : l_乱数.Next(2) == 0 ? l_片 : Get_逆相補(l_片), l_乱数));
            }

            var l_結果 = LongReadAssembler.Get_配列群(new LongReadSet(l_リード群, 2));

            var l_配列 = Assert.Single(l_結果);
            Assert.Equal(配列の形.線状, l_配列.A_形);
            Assert.True(l_配列.A_配列 == l_ゲノム || l_配列.A_配列 == Get_逆相補(l_ゲノム));
        }

        // 先頭の側と末尾の側で、挿入と欠失の偏りが違う延ばした配列 (どちらが多くても周長は 1 周ぶんになる)
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 読みの偏りが先頭と末尾で違っても閉じ目を二重にも欠けにもしない(bool p_Is先頭が欠ける)
        {
            var l_ゲノム = Get_乱数の配列(C_ゲノムの長さ, 51);
            var l_先頭の側 = p_Is先頭が欠ける ? Get_欠失を混ぜた配列(l_ゲノム[..6000]) : Get_挿入を混ぜた配列(l_ゲノム[..6000]);
            var l_末尾の側 = p_Is先頭が欠ける ? Get_挿入を混ぜた配列(l_ゲノム[..6000]) : Get_欠失を混ぜた配列(l_ゲノム[..6000]);
            var l_一周 = l_先頭の側 + l_ゲノム[6000..];

            var l_環 = ContigExtender.Get_閉じた環(LongSequence.Get_符号列(l_一周 + l_末尾の側));

            Assert.NotNull(l_環);
            Assert.InRange(l_環.Length, l_一周.Length - 5, l_一周.Length + 5);
        }

        // 読みの偏りに加えて、重なりの目印より手前 (先頭の近く) で末尾の側にだけ挿入がある延ばした配列
        [Fact]
        public void 重なりの先頭の近くに挿入があっても先頭から測る()
        {
            var l_ゲノム = Get_乱数の配列(C_ゲノムの長さ, 52);
            var l_一周 = Get_挿入を混ぜた配列(l_ゲノム[..6000]) + l_ゲノム[6000..];
            var l_末尾の側 = l_ゲノム[..8] + "GAT" + l_ゲノム[8..6000];

            var l_環 = ContigExtender.Get_閉じた環(LongSequence.Get_符号列(l_一周 + l_末尾の側));

            Assert.NotNull(l_環);
            Assert.InRange(l_環.Length, l_一周.Length - 2, l_一周.Length + 2);
        }

        [Fact]
        public void 目印は逆相補でも同じ値になる()
        {
            var l_配列 = Get_乱数の配列(500, 5);

            var l_順 = Minimizer.Get_目印群(LongSequence.Get_符号列(l_配列)).Select(x => x >> 32).ToHashSet();
            var l_逆 = Minimizer.Get_目印群(LongSequence.Get_符号列(Get_逆相補(l_配列))).Select(x => x >> 32).ToHashSet();

            Assert.True(l_順.Intersect(l_逆).Count() >= l_順.Count * 9 / 10);
        }

        [Fact]
        public void 端の積み上がりは散らばっていても最も多い位置を返す()
        {
            var l_数 = new long[10000];
            l_数[120] = 40;
            l_数[140] = 30;
            l_数[160] = 20;
            l_数[5000] = 2;

            Assert.Equal(120, LongReadTopology.Get_端の位置(l_数, p_Is環: false));
            Assert.Null(LongReadTopology.Get_端の位置(new long[10000], p_Is環: false));
        }

        [Fact]
        public void 先頭と末尾の同じ配列は末端反復の長さになる()
        {
            var l_反復 = Get_乱数の配列(600, 6);
            var l_配列 = l_反復 + Get_乱数の配列(5000, 7) + l_反復;

            Assert.Equal(l_反復.Length, LongReadAssembler.Get_両端の反復長(l_配列), 10D);
            Assert.Equal(0, LongReadAssembler.Get_両端の反復長(Get_乱数の配列(5000, 8)));
        }

        [Fact]
        public void 両端に残ったアダプターは落とす()
        {
            var l_本体 = Get_乱数の配列(2000, 9);
            var l_リード = "AATGTACTT" + LongReadLoader.C_アダプター + l_本体 + Get_逆相補(LongReadLoader.C_アダプター) + "AAGT";

            Assert.Equal(l_本体, LongReadLoader.Get_アダプターを除いた配列(l_リード));
            Assert.Equal(l_本体, LongReadLoader.Get_アダプターを除いた配列(l_本体));
        }

        [Fact]
        public void 両端に残ったrapidのアダプターはバーコードごと落とす()
        {
            var l_本体 = Get_乱数の配列(2000, 9);
            var l_バーコード = Get_乱数の配列(90, 12);
            var l_違いのあるアダプター = LongReadLoader.C_rapidのアダプター.Remove(10, 1).Insert(20, "A");

            Assert.Equal(l_本体, LongReadLoader.Get_rapidのアダプターを除いた配列(l_バーコード + LongReadLoader.C_rapidのアダプター + l_本体));
            Assert.Equal(l_本体, LongReadLoader.Get_rapidのアダプターを除いた配列(l_バーコード + l_違いのあるアダプター + l_本体 + Get_逆相補(l_バーコード + LongReadLoader.C_rapidのアダプター)));
            Assert.Equal(l_本体, LongReadLoader.Get_rapidのアダプターを除いた配列(l_本体));
        }

        [Fact]
        public void 端の集まりが2か所にあって絞れない環は環状と決めない()
        {
            var l_順 = new long[20000];
            l_順[1000] = 500;
            l_順[9000] = 400;

            var l_形 = LongReadTopology.Get_形を決めた環(Get_乱数の配列(20000, 10), l_順, new long[20000], new int[20000]);

            Assert.Equal(配列の形.保留, l_形.A_形);
        }

        // 株ごとのリードの本数。半々に近くても、本体はどちらか片方の株そのものになる
        [Theory]
        [InlineData(150, 150)]
        [InlineData(170, 130)]
        [InlineData(210, 90)]
        public void 近い株の混ざりは本体を行き来させず少ない方を別の配列にする(int p_多い本数, int p_少ない本数)
        {
            var l_株A = Get_乱数の配列(C_ゲノムの長さ, 11);
            var l_塩基群 = l_株A.ToCharArray();
            for (var l_位置 = 1000; l_位置 < 11000; l_位置 += 97)
            {
                l_塩基群[l_位置] = "ACGT"[("ACGT".IndexOf(l_塩基群[l_位置]) + 1) % 4];
            }

            var l_株B = new string(l_塩基群);
            var l_乱数 = new Random(12);
            List<byte[]> l_リード群 = [];
            foreach (var (l_ゲノム, l_本数) in new[] { (l_株A, p_多い本数), (l_株B, p_少ない本数) })
            {
                for (var l_番 = 0; l_番 < l_本数; l_番++)
                {
                    var l_片 = (l_ゲノム + l_ゲノム).Substring(l_乱数.Next(l_ゲノム.Length), l_乱数.Next(2000, 6000));
                    l_リード群.Add(Get_リード(l_乱数.Next(2) == 0 ? l_片 : Get_逆相補(l_片), l_乱数));
                }
            }

            var l_結果 = LongReadAssembler.Get_配列群(new LongReadSet(l_リード群, 2));

            var l_本体 = Assert.Single(l_結果, static x => x.A_少数側 is null);
            var l_Is本体がA = Is回転で一致(l_株A, l_本体.A_配列);
            Assert.True(l_Is本体がA || Is回転で一致(l_株B, l_本体.A_配列));
            if (p_多い本数 > p_少ない本数)
            {
                Assert.True(l_Is本体がA);
            }

            var l_少数側 = Assert.Single(l_結果, static x => x.A_少数側 is not null);
            var l_他の株 = l_Is本体がA ? l_株B : l_株A;
            Assert.True(Is回転で一致(l_他の株, l_少数側.A_配列));
            Assert.True(l_少数側.A_配列.Length > 9000);
            Assert.Equal(1, l_少数側.A_少数側!.A_親番号);
            Assert.InRange(l_少数側.A_少数側.A_割合, (double)p_少ない本数 / (p_多い本数 + p_少ない本数) - 0.1D, (double)p_少ない本数 / (p_多い本数 + p_少ない本数) + 0.1D);
            Assert.Equal(1, l_本体.A_少数側の数);
        }

        [Fact]
        public void 途中の抜けた株が混ざっても渡した種は切れずに組み上がる()
        {
            var l_全長 = Get_乱数の配列(20000, 31);
            var l_抜け = l_全長[..8000] + l_全長[12000..];
            var l_乱数 = new Random(32);
            List<byte[]> l_リード群 = [];
            foreach (var (l_ゲノム, l_本数) in new[] { (l_全長, 120), (l_抜け, 80) })
            {
                for (var l_番 = 0; l_番 < l_本数; l_番++)
                {
                    var l_長さ = l_乱数.Next(2000, 6000);
                    var l_片 = l_ゲノム.Substring(l_乱数.Next(l_ゲノム.Length - l_長さ), l_長さ);
                    l_リード群.Add(Get_リード(l_乱数.Next(2) == 0 ? l_片 : Get_逆相補(l_片), l_乱数));
                }
            }

            var l_結果 = LongReadAssembler.Get_組み上げた配列群(new LongReadSet(l_リード群, 2), 1000, null, (LongSequence.Get_符号列(l_全長), false));

            Assert.NotNull(l_結果);
            // 両端の数百塩基は、当たるリードが少ないので短くなることがある
            Assert.InRange(l_結果[0].A_配列.Length, l_全長.Length - 1000, l_全長.Length + 60);
        }

        [Fact]
        public void 似た区間を持つ浅い別の種の配列は深い種の塩基に書き換えない()
        {
            var l_種A = Get_乱数の配列(C_ゲノムの長さ, 21);
            var l_塩基群 = l_種A[4000..7000].ToCharArray();
            for (var l_位置 = 30; l_位置 < l_塩基群.Length; l_位置 += 40)
            {
                l_塩基群[l_位置] = "ACGT"[("ACGT".IndexOf(l_塩基群[l_位置]) + 1) % 4];
            }

            var l_種B = Get_乱数の配列(4500, 22) + new string(l_塩基群) + Get_乱数の配列(4500, 24);
            var l_乱数 = new Random(23);
            List<byte[]> l_リード群 = [];
            foreach (var (l_ゲノム, l_本数) in new[] { (l_種A, 300), (l_種B, 90) })
            {
                for (var l_番 = 0; l_番 < l_本数; l_番++)
                {
                    var l_片 = (l_ゲノム + l_ゲノム).Substring(l_乱数.Next(l_ゲノム.Length), l_乱数.Next(2000, 6000));
                    l_リード群.Add(Get_リード(l_乱数.Next(2) == 0 ? l_片 : Get_逆相補(l_片), l_乱数));
                }
            }

            var l_結果 = LongReadAssembler.Get_配列群(new LongReadSet(l_リード群, 2));

            Assert.Equal(2, l_結果.Count);
            Assert.True(Is回転で一致(l_種A, l_結果[0].A_配列));
            Assert.True(Is回転で一致(l_種B, l_結果[1].A_配列));
        }

        // 10 本のリードで組んだ少ない株の配列が、組み直した後に無くなる場面
        [Theory]
        // リードの半分より多くが外すリード: 無くなってよく、残して書く配列として返る
        [InlineData(6, true, false, true, 1)]
        // ちょうど半分や、外すリードがない配列は失えない
        [InlineData(5, true, false, false, 0)]
        [InlineData(0, true, false, false, 0)]
        // 本体は、外すリードの配列だけが残っても失えない
        [InlineData(10, false, false, false, 0)]
        // 混入を疑う配列は、無くなっても数えない
        [InlineData(0, true, true, true, 0)]
        public void 外すリードが過半の配列だけは組み直しで無くなってよい(int p_外す本数, bool p_Is本体が残る, bool p_Is混入の疑い, bool p_期待, int p_無くなる数)
        {
            const int C_株ごとの本数 = 10;
            var l_本体 = Get_乱数の配列(8000, 61);
            var l_少ない株 = Get_乱数の配列(3000, 62);
            var l_乱数 = new Random(63);
            List<byte[]> l_リード群 = [];
            foreach (var l_配列 in new[] { l_本体, l_少ない株 })
            {
                for (var l_番 = 0; l_番 < C_株ごとの本数; l_番++)
                {
                    var l_片 = l_配列.Substring(l_乱数.Next(l_配列.Length - 2000), 2000);
                    l_リード群.Add(Get_リード(l_番 % 2 == 0 ? l_片 : Get_逆相補(l_片), l_乱数));
                }
            }

            var l_本体の配列 = new 形を決めた配列(l_本体, 配列の形.断片) { A_混入 = new 混入の判定(1, 1D, false) };
            var l_少ない株の配列 = new 形を決めた配列(l_少ない株, 配列の形.断片) { A_混入 = new 混入の判定(2, 0.3D, p_Is混入の疑い) };

            var l_Is残る = LongReadAssembler.Is配列が残る(
                new LongReadSet(l_リード群, 2),
                [l_本体の配列, l_少ない株の配列],
                [p_Is本体が残る ? l_本体の配列 : l_少ない株の配列],
                [.. Enumerable.Range(C_株ごとの本数, p_外す本数)],
                out var l_無くなる配列群);

            Assert.Equal(p_期待, l_Is残る);
            Assert.Equal(p_無くなる数, l_無くなる配列群.Count);
            Assert.All(l_無くなる配列群, x => Assert.Same(l_少ない株の配列, x));
        }

        // 列の塩基を、順鎖と逆鎖それぞれ「塩基と本数」で指定する
        [Theory]
        // 順鎖の多数が G を A と読み、逆鎖は G: G にする
        [InlineData('A', "A8G2", "G7A3", 'G')]
        // 逆鎖の多数が C を T と読む: C にする
        [InlineData('T', "C7T3", "T8C2", 'C')]
        // 反対の鎖に C がまったく出ない割れ方は直さない
        [InlineData('T', "T10", "C6T4", 'T')]
        // 両鎖が同じ塩基なら直さない
        [InlineData('A', "A8G2", "A9G1", 'A')]
        // 置き換わりでない割れ方 (A と C) は直さない
        [InlineData('A', "A8C2", "C7A3", 'A')]
        public void 鎖で割れた列はGかCを読んだ鎖に合わせる(char p_今, string p_順, string p_逆, char p_期待)
        {
            var l_配列 = LongSequence.Get_符号列("TGCAT" + p_今 + "GATCG");
            List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_並び群 = [];
            foreach (var (l_指定, l_Is逆) in new[] { (p_順, false), (p_逆, true) })
            {
                foreach (Match l_組 in Regex.Matches(l_指定, "([ACGT])([0-9]+)"))
                {
                    for (var l_番 = 0; l_番 < int.Parse(l_組.Groups[2].Value, CultureInfo.InvariantCulture); l_番++)
                    {
                        var l_リード = (byte[])l_配列.Clone();
                        l_リード[5] = LongSequence.Get_符号列(l_組.Groups[1].Value)[0];
                        l_並び群.Add((l_リード, new BaseAlignment(0, [.. Enumerable.Range(0, l_配列.Length + 1)]), l_Is逆));
                    }
                }
            }

            var (l_直した, _) = ConsensusPolisher.Get_鎖で割れた塩基を直した配列(l_配列, l_並び群);

            Assert.Equal("TGCAT" + p_期待 + "GATCG", LongSequence.Get_文字列(l_直した));
        }

        // 順鎖と逆鎖それぞれの、足した方を読むリードと今の配列どおりに読むリードの本数
        [Theory]
        // 両鎖の多数が 1 単位多い: 足す
        [InlineData(8, 2, 6, 4, true)]
        // 片方の鎖は少数でも、両鎖を合わせて半分以上: 足す
        [InlineData(9, 1, 2, 8, true)]
        // 片方の鎖は多数でも、両鎖を合わせると半分に満たない: 足さない
        [InlineData(7, 3, 2, 8, false)]
        // 片方の鎖にしか出ない: 足さない
        [InlineData(9, 1, 0, 10, false)]
        // どちらの鎖も半分に満たない: 足さない
        [InlineData(4, 6, 4, 6, false)]
        public void 両鎖が支持する欠けた反復の単位を足す(int p_順の足し, int p_順の今, int p_逆の足し, int p_逆の今, bool p_Is足す)
        {
            const string C_左 = "GCATGGCCTAGCTAG";
            const string C_右 = "GACCTAGGATCCGTA";
            var l_配列 = LongSequence.Get_符号列(C_左 + "TCTCTC" + C_右);
            var l_長い配列 = LongSequence.Get_符号列(C_左 + "TCTCTCTC" + C_右);
            var l_位置 = C_左.Length + 5;
            List<(byte[] A_リード, BaseAlignment A_並び, bool A_Is逆)> l_並び群 = [];
            foreach (var (l_足し, l_今, l_Is逆) in new[] { (p_順の足し, p_順の今, false), (p_逆の足し, p_逆の今, true) })
            {
                for (var l_番 = 0; l_番 < l_足し; l_番++)
                {
                    // 足した 2 塩基は、直前の列の挿入として並ぶ
                    l_並び群.Add((l_長い配列, new BaseAlignment(0, [.. Enumerable.Range(0, l_配列.Length + 1).Select(x => x <= l_位置 ? x : x + 2)]), l_Is逆));
                }

                for (var l_番 = 0; l_番 < l_今; l_番++)
                {
                    l_並び群.Add((l_配列, new BaseAlignment(0, [.. Enumerable.Range(0, l_配列.Length + 1)]), l_Is逆));
                }
            }

            var l_欠け = ConsensusPolisher.Get_欠けた塩基(l_配列, l_並び群, 0, l_配列.Length);

            if (p_Is足す)
            {
                var (l_足す位置, l_塩基) = Assert.Single(l_欠け);
                Assert.Equal(l_位置, l_足す位置);
                Assert.Equal("TC", LongSequence.Get_文字列(l_塩基));
            }
            else
            {
                Assert.Empty(l_欠け);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 種から決まる乱数の配列
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Concat(Enumerable.Range(0, p_長さ).Select(_ => "ACGT"[l_乱数.Next(4)]));
        }

        /// <summary>
        /// 100 塩基ごとに 1 塩基を除いた配列
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>除いた配列</returns>
        private static string Get_欠失を混ぜた配列(string p_配列)
        {
            return string.Concat(p_配列.Where(static (_, x) => x % 100 != 99));
        }

        /// <summary>
        /// 100 塩基ごとに 1 塩基を足した配列
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>足した配列</returns>
        private static string Get_挿入を混ぜた配列(string p_配列)
        {
            return string.Concat(p_配列.Select(static (c, x) => x % 100 == 99 ? $"{c}A" : $"{c}"));
        }

        /// <summary>
        /// 逆相補
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>逆相補</returns>
        private static string Get_逆相補(string p_配列)
        {
            return LongSequence.Get_文字列(LongSequence.Get_逆相補(LongSequence.Get_符号列(p_配列)));
        }

        /// <summary>
        /// 誤りを混ぜた符号の列
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_乱数">乱数</param>
        /// <returns>リード</returns>
        private static byte[] Get_リード(string p_配列, Random p_乱数)
        {
            var l_結果 = new StringBuilder(p_配列.Length + 200);
            foreach (var l_塩基 in p_配列)
            {
                var l_値 = p_乱数.NextDouble();
                if (l_値 < C_誤り率 / 3)
                {
                    _ = l_結果.Append("ACGT"[p_乱数.Next(4)]);
                }
                else if (l_値 < C_誤り率 * 2 / 3)
                {
                    _ = l_結果.Append(l_塩基).Append("ACGT"[p_乱数.Next(4)]);
                }
                else if (l_値 >= C_誤り率)
                {
                    _ = l_結果.Append(l_塩基);
                }
            }

            return LongSequence.Get_符号列(l_結果.ToString());
        }

        /// <summary>
        /// どちらかの向きの回転と一致するか
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_配列">環の配列</param>
        /// <returns>一致すれば真</returns>
        private static bool Is回転で一致(string p_ゲノム, string p_配列)
        {
            var l_二周 = p_ゲノム + p_ゲノム;
            return l_二周.Contains(p_配列, StringComparison.Ordinal) || l_二周.Contains(Get_逆相補(p_配列), StringComparison.Ordinal);
        }

        #endregion
    }
}
