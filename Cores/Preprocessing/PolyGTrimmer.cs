using System.Globalization;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.Preprocessing
{
    /// <summary>
    /// リードの末尾に並ぶ、読めなかった所の G を削る
    /// </summary>
    /// <remarks>
    /// 2 色で読む機械 (NextSeq・NovaSeq など) は、光らない所を G と読む。断片を読み終えた先などに、品質の高い G が並ぶことがある。
    /// ゲノムに本物の G (C) の連続があれば、両鎖のリードで末尾の G と末尾の C が同じくらい出る。
    /// そこで、標本で末尾の G だけが目立って多いファイルに限って削る。それ以外のファイルには触れない (結果は削らない場合とまったく同じ)。
    /// リードの数と順は変えない (組の対応を保つ)。
    /// </remarks>
    internal static class PolyGTrimmer
    {
        #region 定数

        /// <summary>
        /// 働くかを決めるために見る、先頭のリードの数
        /// </summary>
        public const int C_標本数 = 100_000;

        /// <summary>
        /// 標本で、末尾に同じ塩基がこれ以上続くリードを数える
        /// </summary>
        public const int C_数える長さ = 15;

        /// <summary>
        /// 末尾に G の並ぶリードが、標本のこの分の 1 以上なら働く
        /// </summary>
        public const int C_割合の分母 = 5_000;

        /// <summary>
        /// 末尾に G の並ぶリードが、C の並ぶリードと T の並ぶリードの多いほうのこの倍以上なら働く
        /// </summary>
        public const int C_ほかの塩基との比 = 5;

        /// <summary>
        /// 削る区間の長さの下限
        /// </summary>
        public const int C_削る最短 = 10;

        /// <summary>
        /// 削る区間で許す G でない塩基は、区間の長さのこの分の 1 まで
        /// </summary>
        public const int C_違いを許す分母 = 8;

        /// <summary>
        /// 削ったリードのファイル名の書式 (ライブラリの番号, 1 か 2)
        /// </summary>
        private const string C_ファイル名の書式 = "lib{0}_{1}_polyg.fastq";

        /// <summary>
        /// 圧縮したファイルの拡張子
        /// </summary>
        private const string C_圧縮の拡張子 = ".gz";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 末尾の G が目立つファイルのリードを削り、削ったファイルに差し替える
        /// </summary>
        /// <param name="p_引数">実行時引数 (削ったファイルはパスを差し替える)</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        public static void V_削る(Parameters p_引数, string p_一時ディレクトリ)
        {
            if (p_引数.A_アダプター切り == アダプター切り.しない)
            {
                return;
            }

            for (var l_番号 = 0; l_番号 < p_引数.A_ライブラリ数; l_番号++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_番号];
                var l_ライブラリ番号 = l_番号 + 1;
                string[] l_後 = [l_順リード, l_逆リード];
                _ = Parallel.For(0, l_後.Length, i => l_後[i] = Get_削ったファイル(l_後[i], p_一時ディレクトリ, l_ライブラリ番号, i + 1));
                if (l_後[0] != l_順リード || l_後[1] != l_逆リード)
                {
                    p_引数.Set_切ったリード(l_番号, l_後[0], l_後[1]);
                }
            }
        }

        /// <summary>
        /// 標本で、末尾の G だけが目立って多いか
        /// </summary>
        /// <param name="p_標本">塩基列の標本</param>
        /// <returns>削るべきなら真</returns>
        public static bool Is削る(IReadOnlyCollection<string> p_標本)
        {
            var l_G = Get_数('G');
            return l_G > 0 && l_G * C_割合の分母 >= p_標本.Count && l_G >= C_ほかの塩基との比 * Math.Max(Get_数('C'), Get_数('T'));

            int Get_数(char p_塩基)
            {
                return p_標本.Count(x => x.Length - x.AsSpan().TrimEnd(p_塩基).Length >= C_数える長さ);
            }
        }

        /// <summary>
        /// 末尾の G の並びを除いた長さ (全部が G のリードでも 1 塩基は残す)
        /// </summary>
        /// <param name="p_配列">塩基列</param>
        /// <returns>残す長さ</returns>
        public static int Get_残す長さ(ReadOnlySpan<char> p_配列)
        {
            var l_残す = p_配列.Length;
            var l_違い = 0;
            for (var l_長さ = 1; l_長さ <= p_配列.Length; l_長さ++)
            {
                var l_IsG = p_配列[^l_長さ] is 'G' or 'g';
                l_違い += l_IsG ? 0 : 1;
                if (l_長さ < C_削る最短)
                {
                    continue;
                }

                if (l_違い * C_違いを許す分母 > l_長さ)
                {
                    break;
                }

                if (l_IsG)
                {
                    l_残す = p_配列.Length - l_長さ;
                }
            }

            return Math.Max(l_残す, Math.Min(1, p_配列.Length));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 ファイルの末尾の G を削って書き出す
        /// </summary>
        /// <param name="p_パス">リードのファイル (シングルエンドの相方なら空)</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        /// <param name="p_ライブラリ番号">1 始まりのライブラリの番号</param>
        /// <param name="p_読み番号">1 か 2</param>
        /// <returns>削ったファイルのパス、削らなければ元のパス</returns>
        private static string Get_削ったファイル(string p_パス, string p_一時ディレクトリ, int p_ライブラリ番号, int p_読み番号)
        {
            if (string.IsNullOrWhiteSpace(p_パス) || !Is削る(Get_標本(p_パス)))
            {
                return p_パス;
            }

            var l_置き場所 = Path.Combine(p_一時ディレクトリ, AdapterTrimmer.C_置き場所名);
            _ = Directory.CreateDirectory(l_置き場所);
            var l_Is圧縮 = !中間データ置き場.A_Is有効;
            var l_出力 = Path.Combine(l_置き場所, string.Format(CultureInfo.InvariantCulture, C_ファイル名の書式, p_ライブラリ番号, p_読み番号) + (l_Is圧縮 ? C_圧縮の拡張子 : string.Empty));
            var l_総数 = 0L;
            var l_削った数 = 0L;
            using (var l_読み込み = new FastqReader(p_パス))
            using (var l_書き込み = new FastqWriter(l_出力, l_Is圧縮))
            {
                while (l_読み込み.Has続き())
                {
                    var (l_ID, l_配列, l_クオリティ) = l_読み込み.Get_次のレコード();
                    var l_長さ = Get_残す長さ(l_配列);
                    l_総数++;
                    l_削った数 += l_長さ < l_配列.Length ? 1L : 0L;
                    l_書き込み.V_書き込み(l_ID, l_配列[..l_長さ], l_クオリティ[..l_長さ]);
                }
            }

            if (中間データ置き場.A_Is有効)
            {
                // 元の入力はもう読まないので、置き場から外す (ディスク上の入力は消えない)
                中間データ置き場.V_削除(p_パス);
            }

            Logger.V_出力_そのまま(FormattableString.Invariant($"[Info] lib{p_ライブラリ番号} の R{p_読み番号} は、末尾に G の並ぶリードだけが目立って多い (2 色で読む機械で、光らない所が G と読まれたとみられる) ので、末尾の G を削った: {l_総数:N0} 本のうち {l_削った数:N0} 本。削りたくないときは -at off"));
            return l_出力;
        }

        /// <summary>
        /// 先頭のリードを標本として読む
        /// </summary>
        /// <param name="p_パス">リードのファイル</param>
        /// <returns>塩基列の標本</returns>
        private static List<string> Get_標本(string p_パス)
        {
            List<string> l_標本 = [];
            using var l_読み込み = new FastqReader(p_パス);
            while (l_標本.Count < C_標本数 && l_読み込み.Has続き())
            {
                l_標本.Add(l_読み込み.Get_次のリード_軽量().A_生リード!);
            }

            return l_標本;
        }

        #endregion
    }
}
