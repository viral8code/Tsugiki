using System.Text;
using Tsugiki.Commons;
using Tsugiki.Cores.Pipeline;
using Tsugiki.Cores.Preprocessing;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// AdapterTrimmer (相方との重なりで確かめてアダプターを切る) のテスト
    /// </summary>
    public class AdapterTrimmerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// Nextera のアダプター (頭の 19 塩基の先も続ける)
        /// </summary>
        private const string C_アダプター = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC";

        /// <summary>
        /// Nextera のアダプターの頭
        /// </summary>
        private const string C_頭 = "CTGTCTCTTATACACATCT";

        /// <summary>
        /// リード長
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// 品質の文字 (Phred 40)
        /// </summary>
        private const char C_品質の文字 = 'I';

        /// <summary>
        /// 乱数の種
        /// </summary>
        private const int C_乱数の種 = 8;

        /// <summary>
        /// FASTA の見出しの印
        /// </summary>
        private const char C_見出しの印 = '>';

        #endregion

        #region 内部変数

        /// <summary>
        /// 検証用の作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), $"tsugiki_trim_{Guid.NewGuid():N}");

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリを作る
        /// </summary>
        public AdapterTrimmerTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            中間データ置き場.A_Is有効 = false;
            ConfigurationManager.A_実行時引数 = new Parameters { A_スレッド数 = 2 };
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
        /// 挿入断片がリードより短く、両方のリードに頭があれば、挿入長で切る
        /// </summary>
        [Fact]
        public void 挿入が短ければ挿入長で切る()
        {
            var l_挿入 = Get_乱数配列(new Random(C_乱数の種), 90);
            var (l_R1, l_R2) = Get_対(l_挿入);

            Assert.Equal(90, AdapterTrimmer.Get_切る長さ(l_R1, l_R2, C_頭));
        }

        /// <summary>
        /// 片方のリードの頭が読み誤りで崩れていても、もう片方の頭を重なりで確かめて両方を切る
        /// </summary>
        [Fact]
        public void 片方だけに頭があっても重なりで確かめて切る()
        {
            var l_挿入 = Get_乱数配列(new Random(C_乱数の種), 80);
            var (l_R1, l_R2) = Get_対(l_挿入);
            var l_崩した = new StringBuilder(l_R2);
            l_崩した[80] = 'A';
            l_崩した[85] = 'A';
            l_崩した[90] = 'G';

            Assert.DoesNotContain(80, AdapterTrimmer.Get_頭の候補(l_崩した.ToString(), C_頭));
            Assert.Equal(80, AdapterTrimmer.Get_切る長さ(l_R1, l_崩した.ToString(), C_頭));
        }

        /// <summary>
        /// 比べる長さが 12 以上なら頭との 1 塩基の違いを許し、2 塩基は許さない
        /// </summary>
        [Fact]
        public void 頭の1塩基の違いは許す()
        {
            var l_前 = Get_乱数配列(new Random(C_乱数の種), 50);
            var l_1違い = l_前 + "CTGTCTCTAATACACATCT" + "GGGGG";
            var l_2違い = l_前 + "CTGTCTCTAATACAGATCT" + "GGGGG";

            Assert.Contains(50, AdapterTrimmer.Get_頭の候補(l_1違い, C_頭));
            Assert.DoesNotContain(50, AdapterTrimmer.Get_頭の候補(l_2違い, C_頭));
        }

        /// <summary>
        /// 末端に残った頭の一部は 5 塩基以上なら候補にし (12 塩基未満は完全一致)、4 塩基では候補にしない
        /// </summary>
        [Fact]
        public void 末端の頭は5塩基から候補にする()
        {
            var l_前 = Get_乱数配列(new Random(C_乱数の種), 60);

            Assert.Equal([60], AdapterTrimmer.Get_頭の候補(l_前 + "CTGTC", C_頭).Where(x => x >= 60));
            Assert.DoesNotContain(AdapterTrimmer.Get_頭の候補(l_前 + "CTGT", C_頭), static x => x >= 60);
            Assert.DoesNotContain(AdapterTrimmer.Get_頭の候補(l_前 + "CTGACTCTTAT", C_頭), static x => x >= 60);
        }

        /// <summary>
        /// 挿入断片がリードの末尾近くで終わり、末端に頭の 5 塩基だけが残っても、重なりで確かめて切る
        /// </summary>
        [Fact]
        public void 末端に頭の一部が残る組も切る()
        {
            var l_挿入 = Get_乱数配列(new Random(C_乱数の種), C_リード長 - 5);
            var (l_R1, l_R2) = Get_対(l_挿入);

            Assert.Equal(C_リード長 - 5, AdapterTrimmer.Get_切る長さ(l_R1, l_R2, C_頭));
        }

        /// <summary>
        /// 挿入のないアダプター二量体は長さ 0 (組ごと捨てる)
        /// </summary>
        [Fact]
        public void アダプター二量体は0()
        {
            var (l_R1, l_R2) = Get_対(string.Empty);

            Assert.Equal(0, AdapterTrimmer.Get_切る長さ(l_R1, l_R2, C_頭));
        }

        /// <summary>
        /// 挿入断片がリード長以上なら切らない
        /// </summary>
        [Fact]
        public void 挿入が長ければ切らない()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_挿入 = Get_乱数配列(l_乱数, 300);
            var l_R1 = l_挿入[..C_リード長];
            var l_R2 = Util.V_逆相補(l_挿入)[..C_リード長];

            Assert.Null(AdapterTrimmer.Get_切る長さ(l_R1, l_R2, C_頭));
            Assert.Null(AdapterTrimmer.Get_切る長さ(l_挿入[..C_リード長], Util.V_逆相補(l_挿入[..C_リード長]), C_頭));
        }

        /// <summary>
        /// ゲノムにある頭と同じ配列は、相方との重なりが合わないので切らない
        /// </summary>
        [Fact]
        public void ゲノムの中の頭では切らない()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_挿入 = Get_乱数配列(l_乱数, 100) + C_頭 + Get_乱数配列(l_乱数, 200);
            var l_R1 = l_挿入[..C_リード長];
            var l_R2 = Util.V_逆相補(l_挿入)[..C_リード長];

            Assert.Contains(100, AdapterTrimmer.Get_頭の候補(l_R1, C_頭));
            Assert.Null(AdapterTrimmer.Get_切る長さ(l_R1, l_R2, C_頭));
        }

        /// <summary>
        /// 縦列反復の挿入でも、頭がなければ切らない (重なりを自由には探さない)
        /// </summary>
        [Fact]
        public void 縦列反復でも頭がなければ切らない()
        {
            var l_挿入 = string.Concat(Enumerable.Repeat("ACGTTGCA", 40));
            var l_R1 = l_挿入[..C_リード長];
            var l_R2 = Util.V_逆相補(l_挿入)[..C_リード長];

            Assert.Null(AdapterTrimmer.Get_切る長さ(l_R1, l_R2, C_頭));
        }

        /// <summary>
        /// 小文字の塩基でも頭と重なりを見分ける
        /// </summary>
        [Fact]
        public void 小文字でも切る()
        {
            var l_挿入 = Get_乱数配列(new Random(C_乱数の種), 70);
            var (l_R1, l_R2) = Get_対(l_挿入);

            Assert.Equal(70, AdapterTrimmer.Get_切る長さ(l_R1.ToLowerInvariant(), l_R2.ToLowerInvariant(), C_頭));
        }

        /// <summary>
        /// 長さの違う R1 と R2 でも、短いほうに収まる位置で切る
        /// </summary>
        [Fact]
        public void 長さの違う対も切る()
        {
            var l_挿入 = Get_乱数配列(new Random(C_乱数の種), 60);
            var (l_R1, l_R2) = Get_対(l_挿入);

            Assert.Equal(60, AdapterTrimmer.Get_切る長さ(l_R1, l_R2[..100], C_頭));
        }

        /// <summary>
        /// 頭を含むリードが 1% 未満のライブラリには触れない (ファイルを作らず、パスも変えない)
        /// </summary>
        [Fact]
        public void 割合が低ければ触れない()
        {
            var l_引数 = this.Get_引数(p_挿入群: [.. Enumerable.Repeat(300, 200)], p_切り方: アダプター切り.自動);
            var l_元 = l_引数.A_ライブラリ群[0];

            AdapterTrimmer.V_切る(l_引数, this._作業ディレクトリ);

            Assert.Equal(l_元, l_引数.A_ライブラリ群[0]);
            Assert.False(Directory.Exists(Path.Combine(this._作業ディレクトリ, AdapterTrimmer.C_置き場所名)));
        }

        /// <summary>
        /// -at off では、読み抜けが多くても切らない
        /// </summary>
        [Fact]
        public void offでは切らない()
        {
            var l_引数 = this.Get_引数(p_挿入群: [.. Enumerable.Repeat(80, 200)], p_切り方: アダプター切り.しない);
            var l_元 = l_引数.A_ライブラリ群[0];

            AdapterTrimmer.V_切る(l_引数, this._作業ディレクトリ);

            Assert.Equal(l_元, l_引数.A_ライブラリ群[0]);
            Assert.False(Directory.Exists(Path.Combine(this._作業ディレクトリ, AdapterTrimmer.C_置き場所名)));
        }

        /// <summary>
        /// -at on なら頭のないライブラリも切ったファイルに差し替える (中身は変わらない)
        /// </summary>
        [Fact]
        public void onなら割合によらず差し替える()
        {
            var l_引数 = this.Get_引数(p_挿入群: [.. Enumerable.Repeat(300, 50)], p_切り方: アダプター切り.常に);
            var l_元 = l_引数.A_ライブラリ群[0];

            AdapterTrimmer.V_切る(l_引数, this._作業ディレクトリ);

            Assert.NotEqual(l_元, l_引数.A_ライブラリ群[0]);
            Assert.Equal(Get_配列群(l_元.A_順リード), Get_配列群(l_引数.A_ライブラリ群[0].A_順リード));
            Assert.Equal(Get_配列群(l_元.A_逆リード), Get_配列群(l_引数.A_ライブラリ群[0].A_逆リード));
        }

        /// <summary>
        /// 切ったファイルは R1 と R2 の本数・ID が揃い、クオリティも配列と同じ長さに切られ、二量体の組は両方から消える
        /// </summary>
        [Fact]
        public void 切ったファイルは対が揃う()
        {
            var l_引数 = this.Get_引数(p_挿入群: [80, 0, 300, 120, 0, 145], p_切り方: アダプター切り.自動);

            AdapterTrimmer.V_切る(l_引数, this._作業ディレクトリ);

            var (l_切った1, l_切った2) = l_引数.A_ライブラリ群[0];
            var l_レコード1 = Get_レコード群(l_切った1);
            var l_レコード2 = Get_レコード群(l_切った2);
            // 切った組の R2 は k-mer を二重に数えないよう品質を最低にし (塩基列は残す)、R1 と切らなかった組はそのまま
            Assert.Equal([true, false, true, true], l_レコード2.Select(static x => x.A_クオリティ.All(static y => y == (char)Consts.Phredオフセットの既定値)));
            Assert.All(l_レコード1, static x => Assert.All(x.A_クオリティ, static y => Assert.Equal(C_品質の文字, y)));
            Assert.Equal(Get_対(l_レコード1[0].A_配列).A_R2[..80], l_レコード2[0].A_配列);
            Assert.Equal(["@p0", "@p2", "@p3", "@p5"], l_レコード1.Select(static x => x.A_ID));
            Assert.Equal(["@p0", "@p2", "@p3", "@p5"], l_レコード2.Select(static x => x.A_ID));
            Assert.Equal([80, C_リード長, 120, 145], l_レコード1.Select(static x => x.A_配列.Length));
            Assert.Equal([80, C_リード長, 120, 145], l_レコード2.Select(static x => x.A_配列.Length));
            Assert.All(l_レコード1.Concat(l_レコード2), static x => Assert.Equal(x.A_配列.Length, x.A_クオリティ.Length));
            Assert.Contains("lib1 read1: " + Path.Combine(this._作業ディレクトリ, "in_1.fq"), l_引数.ToString(), StringComparison.Ordinal);
        }

        /// <summary>
        /// アダプターの読み抜けだらけのリードも、切れば 1 本に組める (ゲノムの中に頭と同じ配列があっても切れ目にならない)
        /// </summary>
        [Fact]
        public void 読み抜けだらけでも組める()
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_ゲノム = Get_乱数配列(l_乱数, 1_000) + C_頭 + Get_乱数配列(l_乱数, 1_500);
            var l_リード1 = Path.Combine(this._作業ディレクトリ, "app_1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, "app_2.fq");
            using (var l_書き込み1 = new StreamWriter(l_リード1))
            using (var l_書き込み2 = new StreamWriter(l_リード2))
            {
                for (var l_番号 = 0; l_番号 < 1_500; l_番号++)
                {
                    var l_長さ = l_乱数.Next(60, 140);
                    var l_始まり = l_乱数.Next(l_ゲノム.Length - l_長さ + 1);
                    var l_挿入 = l_ゲノム.Substring(l_始まり, l_長さ);
                    var (l_R1, l_R2) = l_乱数.Next(2) == 0 ? Get_対(l_挿入) : Get_対(Util.V_逆相補(l_挿入));
                    V_書き込み_レコード(l_書き込み1, $"@a{l_番号}", l_R1);
                    V_書き込み_レコード(l_書き込み2, $"@a{l_番号}", l_R2);
                }
            }

            var l_出力先 = Path.Combine(this._作業ディレクトリ, "out");
            var l_終了コード = AssemblyApplication.Get_終了コード([Consts.引数キー.リード1のパス, l_リード1, Consts.引数キー.リード2のパス, l_リード2, Consts.引数キー.一時ディレクトリ, l_出力先, Consts.引数キー.kmerカットオフ, "2", Consts.引数キー.k長, "31", Consts.引数キー.ログ水準, Consts.ログ水準名.最小, Consts.引数キー.一時ディレクトリ削除]);

            Assert.Equal(0, l_終了コード);
            var l_unitig群 = File.ReadAllLines(Path.Combine(l_出力先, Consts.Unitigファイル名)).Where(x => x.Length > 0 && x[0] != C_見出しの印).ToList();
            var l_unitig = Assert.Single(l_unitig群);
            Assert.True(l_ゲノム.Contains(l_unitig, StringComparison.Ordinal) || l_ゲノム.Contains(Util.V_逆相補(l_unitig), StringComparison.Ordinal));
            Assert.True(l_unitig.Length > l_ゲノム.Length - 300);
            Assert.False(Directory.Exists(Path.Combine(l_出力先, AdapterTrimmer.C_置き場所名)));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の塩基列
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_乱数配列(Random p_乱数, int p_長さ)
        {
            return new string([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[p_乱数.Next(Consts.塩基文字.Length)])]);
        }

        /// <summary>
        /// 挿入断片から、読み抜けたアダプターと polyA まで読んだリード長の対を作る
        /// </summary>
        /// <param name="p_挿入">挿入断片</param>
        /// <returns>R1 と R2</returns>
        private static (string A_R1, string A_R2) Get_対(string p_挿入)
        {
            var l_尾 = C_アダプター + new string('A', C_リード長);
            return ((p_挿入 + l_尾)[..C_リード長], (Util.V_逆相補(p_挿入) + l_尾)[..C_リード長]);
        }

        /// <summary>
        /// FASTQ の 1 レコードを書く
        /// </summary>
        /// <param name="p_書き込み">書き込み</param>
        /// <param name="p_ID">ID の行</param>
        /// <param name="p_配列">塩基列</param>
        private static void V_書き込み_レコード(StreamWriter p_書き込み, string p_ID, string p_配列)
        {
            p_書き込み.WriteLine(p_ID);
            p_書き込み.WriteLine(p_配列);
            p_書き込み.WriteLine('+');
            p_書き込み.WriteLine(new string(C_品質の文字, p_配列.Length));
        }

        /// <summary>
        /// FASTQ (gzip でもよい) の全レコード
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        /// <returns>レコード</returns>
        private static List<(string A_ID, string A_配列, string A_クオリティ)> Get_レコード群(string p_パス)
        {
            List<(string A_ID, string A_配列, string A_クオリティ)> l_群 = [];
            using var l_読み込み = new Tsugiki.IO.FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                l_群.Add(l_読み込み.Get_次のレコード());
            }

            return l_群;
        }

        /// <summary>
        /// FASTQ の塩基列だけ
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        /// <returns>塩基列</returns>
        private static List<string> Get_配列群(string p_パス)
        {
            return [.. Get_レコード群(p_パス).Select(static x => x.A_配列)];
        }

        /// <summary>
        /// 挿入長ごとに 1 組ずつ (挿入長がリード長以上ならアダプターなし) 書いたライブラリの設定を作る
        /// </summary>
        /// <param name="p_挿入群">組ごとの挿入長</param>
        /// <param name="p_切り方">アダプターの切り方</param>
        /// <returns>設定</returns>
        private Parameters Get_引数(int[] p_挿入群, アダプター切り p_切り方)
        {
            var l_乱数 = new Random(C_乱数の種);
            var l_リード1 = Path.Combine(this._作業ディレクトリ, "in_1.fq");
            var l_リード2 = Path.Combine(this._作業ディレクトリ, "in_2.fq");
            using (var l_書き込み1 = new StreamWriter(l_リード1))
            using (var l_書き込み2 = new StreamWriter(l_リード2))
            {
                for (var l_番号 = 0; l_番号 < p_挿入群.Length; l_番号++)
                {
                    var l_挿入 = Get_乱数配列(l_乱数, p_挿入群[l_番号]);
                    var (l_R1, l_R2) = Get_対(l_挿入);
                    V_書き込み_レコード(l_書き込み1, $"@p{l_番号}", l_R1);
                    V_書き込み_レコード(l_書き込み2, $"@p{l_番号}", l_R2);
                }
            }

            return new Parameters { A_順リードのパス = l_リード1, A_逆リードのパス = l_リード2, A_アダプター切り = p_切り方, A_スレッド数 = 2 };
        }

        #endregion
    }
}
