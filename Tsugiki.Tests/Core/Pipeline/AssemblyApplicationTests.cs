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

        #endregion

        #region 内部メソッド

        /// <summary>
        /// ゲノムから誤りのないペアのリードを作って FASTQ に書く
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_リード1のパス">リード 1 の書き出し先</param>
        /// <param name="p_リード2のパス">リード 2 の書き出し先</param>
        private static void V_書き出し_ペア(string p_ゲノム, Random p_乱数, string p_リード1のパス, string p_リード2のパス)
        {
            var l_品質 = new string(C_品質の文字, C_リード長);
            var l_文1 = new StringBuilder();
            var l_文2 = new StringBuilder();
            for (var l_番号 = 0; l_番号 < C_組数; l_番号++)
            {
                var l_開始 = l_番号 == 0 ? 0 : l_番号 == 1 ? p_ゲノム.Length - C_断片長 : p_乱数.Next(p_ゲノム.Length - C_断片長 + 1);
                var l_断片 = p_ゲノム.Substring(l_開始, C_断片長);
                _ = l_文1.Append(FormattableString.Invariant($"@p{l_番号}/1\n{l_断片[..C_リード長]}\n+\n{l_品質}\n"));
                _ = l_文2.Append(FormattableString.Invariant($"@p{l_番号}/2\n{Util.V_逆相補(l_断片)[..C_リード長]}\n+\n{l_品質}\n"));
            }

            File.WriteAllText(p_リード1のパス, l_文1.ToString());
            File.WriteAllText(p_リード2のパス, l_文2.ToString());
        }

        #endregion
    }
}
