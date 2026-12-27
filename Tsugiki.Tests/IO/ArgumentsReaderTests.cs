using Tsugiki.Commons;
using Tsugiki.IO;

namespace Tsugiki.Tests.IO
{
    /// <summary>
    /// Tsugiki が受け付ける引数と、受け付けない引数の検証
    /// </summary>
    public class ArgumentsReaderTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 項目 odd number
        /// </summary>
        private const string C_項目_odd_number = "odd number";

        /// <summary>
        /// 項目 41
        /// </summary>
        private const string C_項目_41 = "41";

        #endregion

        #region 内部変数

        /// <summary>
        /// 実在するだけのダミーのリードのパス
        /// </summary>
        private readonly string[] _ダミーリードパス = [Path.GetTempFileName(), Path.GetTempFileName()];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 片付ける
        /// </summary>
        public void Dispose()
        {
            foreach (var l_パス in this._ダミーリードパス)
            {
                File.Delete(l_パス);
            }
        }

        /// <summary>
        /// 値のないキーと数でない値は、どのキーの誤りかが分かる理由で断る
        /// </summary>
        /// <param name="p_値">キーに続く値、なければ null</param>
        /// <param name="p_理由">見込む理由</param>
        [Theory]
        [InlineData(null, "-k needs a value")]
        [InlineData("abc", "-k: \"abc\" is not a valid integer")]
        [InlineData("99999999999", "-k: \"99999999999\" is not a valid integer")]
        public void V_値の誤りはキーを示して断る(string? p_値, string p_理由)
        {
            string[] l_引数列 = p_値 is null ? [Consts.引数キー.k長] : [Consts.引数キー.k長, p_値];
            var l_例外 = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数(l_引数列));
            Assert.Equal(p_理由, l_例外.Message);
        }

        /// <summary>
        /// 設定の表は、指定した値をそのまま、指定していないカットオフを auto と書き、空のプライマーは書かない
        /// </summary>
        [Fact]
        public void V_設定の表は自動の値を見分けられる()
        {
            string[] l_入力 = [Consts.引数キー.シングルのパス, this._ダミーリードパス[0], Consts.引数キー.k長, C_項目_41];
            var l_表 = ArgumentsReader.Get_実行時引数(l_入力).ToString();
            Assert.Contains("kmer: 41" + Environment.NewLine, l_表, StringComparison.Ordinal);
            Assert.Contains("kmer cutoff: auto", l_表, StringComparison.Ordinal);
            Assert.DoesNotContain("primers", l_表, StringComparison.Ordinal);
            Assert.Contains("kmer cutoff: 7", ArgumentsReader.Get_実行時引数([.. l_入力, Consts.引数キー.kmerカットオフ, "7"]).ToString(), StringComparison.Ordinal);
        }

        /// <summary>
        /// 長いリードの設定の表は、効かない k-mer の設定を書かない
        /// </summary>
        [Fact]
        public void V_長いリードの設定の表はkmerを書かない()
        {
            var l_表 = ArgumentsReader.Get_実行時引数([Consts.引数キー.長リードのパス, this._ダミーリードパス[0]]).ToString();
            Assert.Contains("long reads: " + this._ダミーリードパス[0], l_表, StringComparison.Ordinal);
            Assert.DoesNotContain("kmer", l_表, StringComparison.Ordinal);
        }

        /// <summary>
        /// ペアのリードと k を読み、k は明示指定として扱う
        /// </summary>
        [Fact]
        public void V_ペアとkを読む()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス[0], Consts.引数キー.リード2のパス, this._ダミーリードパス[1], Consts.引数キー.k長, C_項目_41]);
            Assert.Equal(1, l_引数.A_ライブラリ数);
            Assert.True(l_引数.A_Hasペア);
            Assert.Equal(41, l_引数.A_k長);
            Assert.True(l_引数.A_Isk長明示指定);
        }

        /// <summary>
        /// シングルエンドだけでも読める
        /// </summary>
        [Fact]
        public void V_シングルエンドだけでも読める()
        {
            var l_引数 = ArgumentsReader.Get_実行時引数([Consts.引数キー.シングルのパス, this._ダミーリードパス[0]]);
            Assert.Equal(1, l_引数.A_ライブラリ数);
            Assert.False(l_引数.A_Hasペア);
        }

        /// <summary>
        /// リードを 1 本も指定しなければ止める
        /// </summary>
        [Fact]
        public void V_リードがなければ止める()
        {
            _ = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数([Consts.引数キー.k長, C_項目_41]));
        }

        /// <summary>
        /// 偶数の -k は、k-mer がそれ自身の逆相補と一致しうるので、引数を読む段で止める
        /// </summary>
        /// <param name="p_引数">渡す引数 (空白区切り)</param>
        [Theory]
        [InlineData("-k 32")]
        [InlineData("-k 64")]
        public void V_偶数のkは受け付けない(string p_引数)
        {
            var l_例外 = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス[0], .. p_引数.Split(' ')]));
            Assert.Contains(C_項目_odd_number, l_例外.Message, StringComparison.Ordinal);
        }

        /// <summary>
        /// Tsumiki・Kibako にあって Tsugiki にはまだ無い指定は、知らない引数として止める
        /// </summary>
        /// <param name="p_引数">渡す引数 (空白区切り)</param>
        [Theory]
        [InlineData("-long x")]
        [InlineData("-cov 100")]
        [InlineData("-mode bold")]
        [InlineData("-nmk")]
        [InlineData("-rs")]
        public void V_まだ無い指定は受け付けない(string p_引数)
        {
            _ = Assert.Throws<ArgumentException>(() => ArgumentsReader.Get_実行時引数([Consts.引数キー.リード1のパス, this._ダミーリードパス[0], .. p_引数.Split(' ')]));
        }

        /// <summary>
        /// 間引きの深さを読み、指定しなければ既定値、0 なら間引かない
        /// </summary>
        [Fact]
        public void V_間引きの深さを読む()
        {
            Assert.Equal(Consts.間引き深さの既定値, ArgumentsReader.Get_実行時引数([Consts.引数キー.シングルのパス, this._ダミーリードパス[0]]).A_間引き深さ);
            Assert.Equal(300UL, ArgumentsReader.Get_実行時引数([Consts.引数キー.シングルのパス, this._ダミーリードパス[0], Consts.引数キー.間引き深さ, "300"]).A_間引き深さ);
            Assert.Equal(0UL, ArgumentsReader.Get_実行時引数([Consts.引数キー.シングルのパス, this._ダミーリードパス[0], Consts.引数キー.間引き深さ, "0"]).A_間引き深さ);
        }

        /// <summary>
        /// ヘルプは受け付ける指定だけを並べる
        /// </summary>
        [Fact]
        public void V_ヘルプは受け付ける指定だけを並べる()
        {
            var l_ヘルプ = HelpText.Get_ヘルプ();
            Assert.Contains(Consts.引数キー.k長 + " ", l_ヘルプ, StringComparison.Ordinal);
            Assert.DoesNotContain("-long ", l_ヘルプ, StringComparison.Ordinal);
            Assert.DoesNotContain("-cov ", l_ヘルプ, StringComparison.Ordinal);
        }

        #endregion
    }
}
