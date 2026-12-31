using System.Text;
using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;

namespace Tsugiki.Tests.Core.Pipeline
{
    /// <summary>
    /// 引数を読んでから unitig を書き出すまでを通しで走らせる検証
    /// </summary>
    public class AssemblyApplicationTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 3_000;

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 断片長
        /// </summary>
        private const int C_断片長 = 350;

        /// <summary>
        /// リードの組の数 (深さ 40 倍ほど)
        /// </summary>
        private const int C_組数 = 400;

        /// <summary>
        /// 端に揃える断片の長さの散らばりの幅 (端の反対側でリードの始まりが一点に重ならないように)
        /// </summary>
        private const int C_端の断片長の幅 = 100;

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 8;

        /// <summary>
        /// 品質の文字 (Phred 40)
        /// </summary>
        private const char C_品質の文字 = 'I';

        /// <summary>
        /// k-mer カットオフ (誤りのないリードでは混合モデルが合わず高めに出るので、検証では固定する)
        /// </summary>
        private const string C_kmerカットオフ = "2";

        /// <summary>
        /// FASTA の見出しの印
        /// </summary>
        private const char C_見出しの印 = '>';

        #endregion

        #region 内部変数

        /// <summary>
        /// 検証用の作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), $"tsugiki_app_{Guid.NewGuid():N}");

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリを作る
        /// </summary>
        public AssemblyApplicationTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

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
        /// 反復のない 1 本のゲノムから読んだペアのリードは、ゲノムの一部と一致する unitig 1 本になる
        /// </summary>
        [Fact]
        public void V_反復のないゲノムはunitig1本になる()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_ゲノム = new string([.. Enumerable.Range(0, C_ゲノム長).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)])]);
            var l_リード1 = Path.Combine(this._作業ディレクトリ, "r1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, "r2.fq");
            V_書き出し_ペア(l_ゲノム, l_乱数, l_リード1, l_リード2);
            var l_出力先 = Path.Combine(this._作業ディレクトリ, "out");

            var l_終了コード = AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, Consts.引数キー.kmerカットオフ, C_kmerカットオフ, Consts.引数キー.ログ水準, Consts.ログ水準名.最小, Consts.引数キー.一時ディレクトリ削除]);

            Assert.Equal(0, l_終了コード);
            var l_行群 = File.ReadAllLines(Path.Combine(l_出力先, Consts.Unitigファイル名));
            var l_unitig群 = l_行群.Where(x => x.Length > 0 && x[0] != C_見出しの印).ToList();
            var l_unitig = Assert.Single(l_unitig群);
            Assert.True(l_ゲノム.Contains(l_unitig, StringComparison.Ordinal) || l_ゲノム.Contains(Util.V_逆相補(l_unitig), StringComparison.Ordinal));
            Assert.True(l_unitig.Length > C_ゲノム長 - C_断片長);
        }

        /// <summary>
        /// 継ぎ目を跨ぐリードがあり端の積み上がりもない環状ゲノムは、1 周ぶんを環状として書く
        /// </summary>
        [Fact]
        public void V_環状ゲノムは1周を環状として書く()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_ゲノム = Get_乱数ゲノム(l_乱数, C_ゲノム長);
            var (l_見出し, l_配列) = this.Get_組み上げた1本(l_ゲノム, l_乱数, p_Is環状: true, p_端に揃える数: 0);

            Assert.Contains("circular=true", l_見出し, StringComparison.Ordinal);
            Assert.Equal(C_ゲノム長, l_配列.Length);
            Assert.True((l_ゲノム + l_ゲノム).Contains(l_配列, StringComparison.Ordinal) || (l_ゲノム + l_ゲノム).Contains(Util.V_逆相補(l_配列), StringComparison.Ordinal));
        }

        /// <summary>
        /// 末端反復を持つ線状ゲノムは環に見えるが、両端の積み上がりから末端反復つきの線状として書く
        /// </summary>
        [Fact]
        public void V_末端反復は環にせず線状として書く()
        {
            const int l_反復長 = 200;
            var l_乱数 = new Random(C_乱数の種);
            var l_本体 = Get_乱数ゲノム(l_乱数, C_ゲノム長);
            var l_ゲノム = l_本体 + l_本体[..l_反復長];
            var (l_見出し, l_配列) = this.Get_組み上げた1本(l_ゲノム, l_乱数, p_Is環状: false, p_端に揃える数: 30);

            Assert.Contains(FormattableString.Invariant($"terminal_repeat={l_反復長}"), l_見出し, StringComparison.Ordinal);
            Assert.DoesNotContain("circular", l_見出し, StringComparison.Ordinal);
            Assert.True(l_配列 == l_ゲノム || l_配列 == Util.V_逆相補(l_ゲノム));
        }

        /// <summary>
        /// 深さが目標を大きく超えるときは間引いて組み、間引かないときと同じ 1 本になる
        /// </summary>
        [Fact]
        public void V_深いデータは間引いて組む()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_ゲノム = Get_乱数ゲノム(l_乱数, C_ゲノム長);
            var l_リード1 = Path.Combine(this._作業ディレクトリ, "deep1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, "deep2.fq");
            V_書き出し_ペア(l_ゲノム, l_乱数, l_リード1, l_リード2, p_組数: 20 * C_組数);
            var l_出力先 = Path.Combine(this._作業ディレクトリ, "deep");

            var l_終了コード = AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, Consts.引数キー.間引き深さ, "20", Consts.引数キー.ログ水準, Consts.ログ水準名.最小]);

            Assert.Equal(0, l_終了コード);
            Assert.True(Directory.Exists(Path.Combine(l_出力先, "thinned")));
            var l_unitig = Assert.Single(File.ReadAllLines(Path.Combine(l_出力先, Consts.Unitigファイル名)), x => x.Length > 0 && x[0] != C_見出しの印);
            Assert.True(l_ゲノム.Contains(l_unitig, StringComparison.Ordinal) || l_ゲノム.Contains(Util.V_逆相補(l_unitig), StringComparison.Ordinal));
            Assert.True(l_unitig.Length > C_ゲノム長 - C_断片長);
        }

        /// <summary>
        /// 長い末端反復を持つ線状ゲノムを、端の積み上がりのないリードで読むと、深さの段差から末端反復つきの線状として書く (端は真の端より内側)
        /// </summary>
        [Fact]
        public void V_長い末端反復は深さで線状として書く()
        {
            const int l_本体長 = 16_000;
            const int l_反復長 = 3_000;
            var l_乱数 = new Random(C_乱数の種);
            var l_本体 = Get_乱数ゲノム(l_乱数, l_本体長);
            var l_ゲノム = l_本体 + l_本体[..l_反復長];
            var (l_見出し, l_配列) = this.Get_組み上げた1本(l_ゲノム, l_乱数, p_Is環状: false, p_端に揃える数: 0, p_組数: 10_000);

            Assert.Contains("topology=linear", l_見出し, StringComparison.Ordinal);
            Assert.Contains("terminal_repeat_source=depth ends=approximate", l_見出し, StringComparison.Ordinal);
            var l_反復 = int.Parse(l_見出し.Split(' ').Single(static x => x.StartsWith("terminal_repeat=", StringComparison.Ordinal))["terminal_repeat=".Length..], System.Globalization.CultureInfo.InvariantCulture);
            Assert.InRange(l_反復, l_反復長 - 1_000, l_反復長);
            Assert.Equal(l_配列[..l_反復], l_配列[^l_反復..]);
            Assert.True(l_ゲノム.Contains(l_配列, StringComparison.Ordinal) || l_ゲノム.Contains(Util.V_逆相補(l_配列), StringComparison.Ordinal));
        }

        /// <summary>
        /// 本体と繋がらない浅い配列には混入の疑いの印を付け、本体には付けない
        /// </summary>
        [Fact]
        public void V_浅く繋がらない配列に混入の印を付ける()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_ゲノム = Get_乱数ゲノム(l_乱数, C_ゲノム長);
            var l_混入 = Get_乱数ゲノム(l_乱数, 1_000);
            var l_名前 = Guid.NewGuid().ToString("N");
            var l_リード1 = Path.Combine(this._作業ディレクトリ, l_名前 + "_1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, l_名前 + "_2.fq");
            var l_混入1 = Path.Combine(this._作業ディレクトリ, l_名前 + "_c1.fq");
            var l_混入2 = Path.Combine(this._作業ディレクトリ, l_名前 + "_c2.fq");
            V_書き出し_ペア(l_ゲノム, l_乱数, l_リード1, l_リード2, p_組数: 2 * C_組数, p_端に揃える数: 0);
            V_書き出し_ペア(l_混入, l_乱数, l_混入1, l_混入2, p_組数: C_組数 / 10, p_端に揃える数: 0);
            File.AppendAllText(l_リード1, File.ReadAllText(l_混入1).Replace("@p", "@c", StringComparison.Ordinal));
            File.AppendAllText(l_リード2, File.ReadAllText(l_混入2).Replace("@p", "@c", StringComparison.Ordinal));
            var l_出力先 = Path.Combine(this._作業ディレクトリ, l_名前);

            var l_終了コード = AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, Consts.引数キー.kmerカットオフ, C_kmerカットオフ, Consts.引数キー.ログ水準, Consts.ログ水準名.最小, Consts.引数キー.一時ディレクトリ削除]);

            Assert.Equal(0, l_終了コード);
            var l_行群 = File.ReadAllLines(Path.Combine(l_出力先, Consts.Unitigファイル名));
            var l_組 = Enumerable.Range(0, l_行群.Length / 2).Select(x => (A_見出し: l_行群[2 * x], A_配列: l_行群[(2 * x) + 1])).ToList();
            var l_本体 = Assert.Single(l_組, x => x.A_配列.Length > C_ゲノム長 / 2);
            Assert.DoesNotContain("contamination", l_本体.A_見出し, StringComparison.Ordinal);
            Assert.Contains("component=1", l_本体.A_見出し, StringComparison.Ordinal);
            Assert.Contains(l_組, x => x.A_見出し.Contains("contamination=suspected", StringComparison.Ordinal) && (l_混入.Contains(x.A_配列, StringComparison.Ordinal) || l_混入.Contains(Util.V_逆相補(x.A_配列), StringComparison.Ordinal)));
        }

        /// <summary>
        /// k=63 では切れる浅いリードが、小さい k から順に組むと長く繋がり、ゲノムと違う配列を作らない
        /// </summary>
        [Fact]
        public void V_浅いリードは小さいkから組んで繋がる()
        {
            const int l_長さ = 20_000;
            var l_乱数 = new Random(C_乱数の種);
            var l_ゲノム = new string([.. Enumerable.Range(0, l_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)])]);
            var l_リード1 = Path.Combine(this._作業ディレクトリ, "s1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, "s2.fq");
            V_書き出し_ペア(l_ゲノム, l_乱数, l_リード1, l_リード2, 600);

            var l_段なし = Get_配列群("fixed", Consts.引数キー.k長, "63");
            var l_段あり = Get_配列群("ladder");

            Assert.True(l_段あり.Max(static x => x.Length) > l_段なし.Max(static x => x.Length));
            Assert.All(l_段あり, x => Assert.True(l_ゲノム.Contains(x, StringComparison.Ordinal) || l_ゲノム.Contains(Util.V_逆相補(x), StringComparison.Ordinal)));

            List<string> Get_配列群(string p_名, params string[] p_足す引数)
            {
                var l_出力先 = Path.Combine(this._作業ディレクトリ, p_名);
                Assert.Equal(0, AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, Consts.引数キー.ログ水準, Consts.ログ水準名.最小, .. p_足す引数]));
                return [.. File.ReadAllLines(Path.Combine(l_出力先, Consts.Unitigファイル名)).Where(static x => x.Length > 0 && x[0] != C_見出しの印)];
            }
        }

        /// <summary>
        /// 株が何本も混ざって細切れになれば、k を上げて組み直す。k の指定があれば変えない
        /// </summary>
        /// <param name="p_Isk指定">k を 63 と指定するか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_株が絡んで細切れならkを上げる(bool p_Isk指定)
        {
            const int l_長さ = 6_000;
            const int l_長いリード長 = 250;
            var l_乱数 = new Random(C_乱数の種);
            var l_元 = Enumerable.Range(0, l_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)]).ToArray();

            // 5 つの株の違いが、平均 40 塩基ほどの間隔で並ぶ
            List<string> l_株群 = [.. Enumerable.Range(0, 5).Select(_ => new string([.. l_元.Select(x => l_乱数.Next(200) == 0 ? Consts.塩基文字[(Consts.塩基文字.IndexOf(x) + 1 + l_乱数.Next(3)) % 4] : x)]))];
            List<string>[] l_行群 = [[], []];
            for (var l_番 = 0; l_番 < 3_000; l_番++)
            {
                var l_株 = l_株群[l_番 % l_株群.Count];
                var l_断片 = l_株.Substring(l_乱数.Next(l_長さ - 450), 450);
                l_断片 = l_乱数.Next(2) == 0 ? l_断片 : Util.V_逆相補(l_断片);
                l_行群[0].AddRange([$"@r{l_番}", l_断片[..l_長いリード長], "+", new string(C_品質の文字, l_長いリード長)]);
                l_行群[1].AddRange([$"@r{l_番}", Util.V_逆相補(l_断片)[..l_長いリード長], "+", new string(C_品質の文字, l_長いリード長)]);
            }

            var (l_リード1, l_リード2, l_出力先) = (Path.Combine(this._作業ディレクトリ, "m1.fq"), Path.Combine(this._作業ディレクトリ, "m2.fq"), Path.Combine(this._作業ディレクトリ, "mix"));
            File.WriteAllLines(l_リード1, l_行群[0]);
            File.WriteAllLines(l_リード2, l_行群[1]);
            string[] l_足す引数 = p_Isk指定 ? [Consts.引数キー.k長, "63"] : [];
            Assert.Equal(0, AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, .. l_足す引数]));

            Assert.Equal(!p_Isk指定, File.ReadAllText(Path.Combine(l_出力先, "Tsugiki.log")).Contains("k を 63 から 127 に上げて", StringComparison.Ordinal));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数でゲノムを作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">ゲノムの長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数ゲノム(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(Consts.塩基文字.Length)])]);
        }

        /// <summary>
        /// ゲノムからリードを作って組み上げ、ただ 1 本の配列の見出しと塩基列を返す
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_Is環状">環状のゲノムとしてリードを作るか</param>
        /// <param name="p_端に揃える数">左端・右端にそれぞれ揃える断片の数 (線状の分子の端)</param>
        /// <param name="p_組数">ペアの数</param>
        /// <returns>見出しと塩基列</returns>
        private (string A_見出し, string A_配列) Get_組み上げた1本(string p_ゲノム, Random p_乱数, bool p_Is環状, int p_端に揃える数, int p_組数 = C_組数)
        {
            var l_名前 = Guid.NewGuid().ToString("N");
            var l_リード1 = Path.Combine(this._作業ディレクトリ, l_名前 + "_1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, l_名前 + "_2.fq");
            V_書き出し_ペア(p_ゲノム, p_乱数, l_リード1, l_リード2, p_組数, p_Is環状, p_端に揃える数);
            var l_出力先 = Path.Combine(this._作業ディレクトリ, l_名前);
            var l_終了コード = AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, Consts.引数キー.kmerカットオフ, C_kmerカットオフ, Consts.引数キー.ログ水準, Consts.ログ水準名.最小, Consts.引数キー.一時ディレクトリ削除]);
            Assert.Equal(0, l_終了コード);
            var l_行群 = File.ReadAllLines(Path.Combine(l_出力先, Consts.Unitigファイル名));
            Assert.Equal(2, l_行群.Length);
            return (l_行群[0], l_行群[1]);
        }

        /// <summary>
        /// ゲノムから誤りのないペアのリードを作って FASTQ に書く
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_リード1のパス">リード 1 の書き出し先</param>
        /// <param name="p_リード2のパス">リード 2 の書き出し先</param>
        /// <param name="p_組数">ペアの数</param>
        /// <param name="p_Is環状">環状のゲノムとして、継ぎ目を跨ぐ断片も作るか</param>
        /// <param name="p_端に揃える数">左端・右端にそれぞれ揃える断片の数 (線状の分子の端)</param>
        private static void V_書き出し_ペア(string p_ゲノム, Random p_乱数, string p_リード1のパス, string p_リード2のパス, int p_組数 = C_組数, bool p_Is環状 = false, int p_端に揃える数 = 1)
        {
            var l_品質 = new string(C_品質の文字, C_リード長);
            var l_文1 = new StringBuilder();
            var l_文2 = new StringBuilder();
            var l_二周 = p_ゲノム + p_ゲノム;
            for (var l_番号 = 0; l_番号 < p_組数; l_番号++)
            {
                var l_断片長 = l_番号 < 2 * p_端に揃える数 ? C_断片長 - (l_番号 % C_端の断片長の幅) : C_断片長;
                var l_開始 = l_番号 < p_端に揃える数 ? 0 : l_番号 < 2 * p_端に揃える数 ? p_ゲノム.Length - l_断片長 : p_乱数.Next(p_Is環状 ? p_ゲノム.Length : p_ゲノム.Length - C_断片長 + 1);
                var l_断片 = l_二周.Substring(l_開始, l_断片長);
                _ = l_文1.Append(FormattableString.Invariant($"@p{l_番号}/1\n{l_断片[..C_リード長]}\n+\n{l_品質}\n"));
                _ = l_文2.Append(FormattableString.Invariant($"@p{l_番号}/2\n{Util.V_逆相補(l_断片)[..C_リード長]}\n+\n{l_品質}\n"));
            }

            File.WriteAllText(p_リード1のパス, l_文1.ToString());
            File.WriteAllText(p_リード2のパス, l_文2.ToString());
        }

        #endregion
    }
}
