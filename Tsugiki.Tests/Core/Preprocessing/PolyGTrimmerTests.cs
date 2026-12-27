using Tsugiki.Commons;
using Tsugiki.Cores.Preprocessing;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Tests.Core.Preprocessing
{
    /// <summary>
    /// PolyGTrimmer (リードの末尾に並ぶ G を削る) のテスト
    /// </summary>
    public class PolyGTrimmerTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// G で終わらない、リードの本体
        /// </summary>
        private const string C_本体 = "ACGTTGCATGCCATTACGGATCCA";

        #endregion

        #region 内部変数

        /// <summary>
        /// 検証用の作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), $"tsugiki_polyg_{Guid.NewGuid():N}");

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 作業ディレクトリを作る
        /// </summary>
        public PolyGTrimmerTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
            中間データ置き場.A_Is有効 = false;
            ConfigurationManager.A_実行時引数 = new Parameters { A_スレッド数 = 1 };
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 作業ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, recursive: true);
            GC.SuppressFinalize(this);
        }

        /// <summary>
        /// 末尾の 10 塩基以上の G だけを、8 塩基に 1 つまでの違いを挟んで削る
        /// </summary>
        /// <param name="p_足す">本体の後ろに足す塩基</param>
        /// <param name="p_残る">足した塩基のうち残る数</param>
        [Theory]
        [InlineData("", 0)]
        [InlineData("GGGGGGGGG", 9)]
        [InlineData("GGGGGGGGGG", 0)]
        [InlineData("GGGGGGGGTGGGGGGGG", 0)]
        [InlineData("GGGGGGGGGGGGGGGGT", 0)]
        [InlineData("GGGGGGGGGGCATCATCA", 18)]
        [InlineData("CCCCCCCCCCCC", 12)]
        public void V_末尾のGだけを削る(string p_足す, int p_残る)
        {
            Assert.Equal(C_本体.Length + p_残る, PolyGTrimmer.Get_残す長さ(C_本体 + p_足す));
        }

        /// <summary>
        /// 全部が G のリードは 1 塩基残し、空のリードは空のまま
        /// </summary>
        [Fact]
        public void V_全部がGなら1塩基残す()
        {
            Assert.Equal(1, PolyGTrimmer.Get_残す長さ(new string('G', 50)));
            Assert.Equal(0, PolyGTrimmer.Get_残す長さ(""));
        }

        /// <summary>
        /// 末尾の G が 0.02% 以上あり、末尾の C と T の 5 倍以上のときだけ削る
        /// </summary>
        /// <param name="p_G">末尾に G の並ぶリードの数 (1 万本のうち)</param>
        /// <param name="p_C">末尾に C の並ぶリードの数</param>
        /// <param name="p_T">末尾に T の並ぶリードの数</param>
        /// <param name="p_期待">削るか</param>
        [Theory]
        [InlineData(0, 0, 0, false)]
        [InlineData(1, 0, 0, false)]
        [InlineData(2, 0, 0, true)]
        [InlineData(50, 10, 0, true)]
        [InlineData(50, 11, 0, false)]
        [InlineData(50, 0, 11, false)]
        [InlineData(50, 50, 0, false)]
        public void V_Gだけが目立つときに働く(int p_G, int p_C, int p_T, bool p_期待)
        {
            Assert.Equal(p_期待, PolyGTrimmer.Is削る(Get_リード群(p_G, p_C, p_T)));
        }

        /// <summary>
        /// 目立つファイルだけを差し替え、リードの数と順と、品質の長さを保つ
        /// </summary>
        [Fact]
        public void V_目立つファイルだけを差し替える()
        {
            var l_引数 = this.Get_引数();
            var (l_元1, l_元2) = l_引数.A_ライブラリ群[0];

            PolyGTrimmer.V_削る(l_引数, this._作業ディレクトリ);

            var (l_後1, l_後2) = l_引数.A_ライブラリ群[0];
            Assert.Equal(l_元1, l_後1);
            Assert.NotEqual(l_元2, l_後2);
            var l_前 = Get_レコード群(l_元2);
            var l_後 = Get_レコード群(l_後2);
            Assert.Equal(l_前.Select(static x => x.A_ID), l_後.Select(static x => x.A_ID));
            Assert.All(l_後, static x => Assert.Equal((C_本体, C_本体.Length), (x.A_配列, x.A_クオリティ.Length)));
        }

        /// <summary>
        /// -at off なら触れない
        /// </summary>
        [Fact]
        public void V_offでは触れない()
        {
            var l_引数 = this.Get_引数();
            l_引数.A_アダプター切り = アダプター切り.しない;
            var l_元 = l_引数.A_ライブラリ群[0];

            PolyGTrimmer.V_削る(l_引数, this._作業ディレクトリ);

            Assert.Equal(l_元, l_引数.A_ライブラリ群[0]);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 末尾に決めた塩基が 15 個並ぶリードを混ぜた、1 万本のリードを作る
        /// </summary>
        /// <param name="p_G">末尾に G の並ぶリードの数</param>
        /// <param name="p_C">末尾に C の並ぶリードの数</param>
        /// <param name="p_T">末尾に T の並ぶリードの数</param>
        /// <returns>塩基列の一覧</returns>
        private static List<string> Get_リード群(int p_G, int p_C, int p_T)
        {
            return [
                .. Enumerable.Repeat(C_本体 + new string('G', PolyGTrimmer.C_数える長さ), p_G),
                .. Enumerable.Repeat(C_本体 + new string('C', PolyGTrimmer.C_数える長さ), p_C),
                .. Enumerable.Repeat(C_本体 + new string('T', PolyGTrimmer.C_数える長さ), p_T),
                .. Enumerable.Repeat(C_本体, 10_000 - p_G - p_C - p_T),
            ];
        }

        /// <summary>
        /// R2 だけに末尾の G が目立つペアのファイルを作り、それを入力にした設定を返す
        /// </summary>
        /// <returns>設定</returns>
        private Parameters Get_引数()
        {
            var l_パス1 = Path.Combine(this._作業ディレクトリ, "in_1.fq");
            var l_パス2 = Path.Combine(this._作業ディレクトリ, "in_2.fq");
            V_書き出し(l_パス1, Get_リード群(0, 0, 0));
            V_書き出し(l_パス2, Get_リード群(50, 0, 0));
            return new Parameters { A_順リードのパス = l_パス1, A_逆リードのパス = l_パス2 };
        }

        /// <summary>
        /// リードを FASTQ に書く
        /// </summary>
        /// <param name="p_パス">書き出し先</param>
        /// <param name="p_リード群">塩基列の一覧</param>
        private static void V_書き出し(string p_パス, List<string> p_リード群)
        {
            using var l_書き込み = new FastqWriter(p_パス);
            for (var l_番号 = 0; l_番号 < p_リード群.Count; l_番号++)
            {
                l_書き込み.V_書き込み($"@p{l_番号}", p_リード群[l_番号], new string('I', p_リード群[l_番号].Length));
            }
        }

        /// <summary>
        /// FASTQ のレコードをすべて読む
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        /// <returns>レコードの一覧</returns>
        private static List<(string A_ID, string A_配列, string A_クオリティ)> Get_レコード群(string p_パス)
        {
            List<(string A_ID, string A_配列, string A_クオリティ)> l_結果 = [];
            using var l_読み込み = new FastqReader(p_パス);
            while (l_読み込み.Has続き())
            {
                l_結果.Add(l_読み込み.Get_次のレコード());
            }

            return l_結果;
        }

        #endregion
    }
}
