using System.Globalization;
using Tsugiki.Commons;
using Tsugiki.IO;
using Tsugiki.Models.Foundation;
using Tsugiki.Utilities;

namespace Tsugiki.Cores.Preprocessing
{
    /// <summary>
    /// ペアエンドのリードから、挿入断片を読み終えた先のアダプターを切る
    /// </summary>
    /// <remarks>
    /// 挿入断片がリード長より短いと、R1 も R2 も挿入断片を読み終えたあとアダプターを読む。このとき R1 の先頭 L 塩基 (L は挿入長) と
    /// R2 の先頭 L 塩基の逆相補は同じ配列になり、どちらのリードも位置 L からアダプターが始まる。
    /// そこで、アダプターの頭が始まる位置を候補にし (途中にあれば頭の全長、末端なら残りの長さだけを比べる)、
    /// 相方との重なりで確かめられた最初の候補で両方を同じ長さに切る。確かめられない候補 (ゲノムにたまたまある頭など) では切らない。
    /// 切った組の R1 と R2 は同じ挿入断片を両鎖で読んでいるので、そのままでは k-mer が 2 回ずつ数えられ、PCR などで入った誤りも 2 回出て、
    /// スペクトルの谷と山を読み違える。そこで R2 の品質を最低にして書き、k-mer の数えと間引きでは R2 を使わない (1 断片に 1 票)。
    /// 塩基列は残すので、リードの始まりの積み上がりと鎖ごとの深さの数え直しは R2 も数える。
    /// 重なりを自由に探すことはしない (挿入断片がリードより長いとき、低複雑度の配列や縦列反復で誤るため)。
    /// 標本でアダプターの頭を含むリードの割合が Consts.アダプターを切る割合 未満のライブラリには触れない (結果は切らない場合とまったく同じ)。
    /// </remarks>
    internal static class AdapterTrimmer
    {
        #region 定数

        /// <summary>
        /// 候補にする、アダプターの頭と比べる長さの下限 (末端に残ったこれより短い頭は切らない)
        /// </summary>
        public const int C_最短の一致 = 5;

        /// <summary>
        /// 比べる長さがこれ以上なら、頭との 1 塩基の違いを許す (未満は完全一致)
        /// </summary>
        public const int C_1違いを許す長さ = 12;

        /// <summary>
        /// 重なりで許す違いは、重なりの長さのこの分の 1 まで
        /// </summary>
        public const int C_違いを許す分母 = 10;

        /// <summary>
        /// 重なりがこれより短いときは、重なりだけでは確かめず、両方のリードの同じ位置に頭があることも求める
        /// </summary>
        public const int C_重なりだけで確かめる最短 = 16;

        /// <summary>
        /// 切ったリードの置き場所 (一時ディレクトリの中)
        /// </summary>
        public const string C_置き場所名 = "trimmed";

        /// <summary>
        /// 切ったリードのファイル名の書式 (ライブラリの番号, 1 か 2)
        /// </summary>
        private const string C_ファイル名の書式 = "lib{0}_{1}.fastq";

        /// <summary>
        /// 圧縮したファイルの拡張子
        /// </summary>
        private const string C_圧縮の拡張子 = ".gz";

        /// <summary>
        /// 一度に読んで並列に調べる組の数
        /// </summary>
        private const int C_まとめる数 = 8192;

        /// <summary>
        /// 切った組の割合が、頭を含むリードの割合のこの倍に満たなければ警告する
        /// </summary>
        private const double C_切りが少ないとみなす比 = 0.5D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 切るべきライブラリのアダプターを切り、そのライブラリのリードを切ったファイルに差し替える
        /// </summary>
        /// <param name="p_引数">実行時引数 (切ったライブラリはパスを差し替える)</param>
        /// <param name="p_一時ディレクトリ">一時ディレクトリ</param>
        public static void V_切る(Parameters p_引数, string p_一時ディレクトリ)
        {
            for (var l_引 = 0; l_引 < p_引数.A_ライブラリ数; l_引++)
            {
                var (l_順リード, l_逆リード) = p_引数.A_ライブラリ群[l_引];
                // シングルエンドは相方で確かめられないので切らない
                if (string.IsNullOrWhiteSpace(l_逆リード) || p_引数.A_アダプター切り == アダプター切り.しない)
                {
                    AdapterSniffer.V_警告_読み抜け(l_順リード);
                    AdapterSniffer.V_警告_読み抜け(l_逆リード);
                    continue;
                }

                var l_標本1 = AdapterSniffer.Get_読み抜けの割合(l_順リード);
                var l_標本2 = AdapterSniffer.Get_読み抜けの割合(l_逆リード);
                var (l_名前, l_割合) = l_標本1.A_割合 >= l_標本2.A_割合 ? l_標本1 : l_標本2;
                Logger.V_出力_そのまま(FormattableString.Invariant($"[Debug] lib{l_引 + 1} のアダプターの頭を含むリードの割合: {l_標本1.A_名前} {l_標本1.A_割合:P2} (R1)、{l_標本2.A_名前} {l_標本2.A_割合:P2} (R2)"));
                if (p_引数.A_アダプター切り == アダプター切り.自動 && l_割合 < Consts.アダプターを切る割合)
                {
                    continue;
                }

                var l_アダプター = AdapterSniffer.C_アダプター群.First(x => x.A_名前 == l_名前).A_配列;
                var l_置き場所 = Path.Combine(p_一時ディレクトリ, C_置き場所名);
                _ = Directory.CreateDirectory(l_置き場所);
                var l_Is圧縮 = !中間データ置き場.A_Is有効;
                var l_出力1 = Path.Combine(l_置き場所, Get_ファイル名(l_引 + 1, 1, l_Is圧縮));
                var l_出力2 = Path.Combine(l_置き場所, Get_ファイル名(l_引 + 1, 2, l_Is圧縮));
                var l_集計 = V_切る_ライブラリ(l_順リード, l_逆リード, l_出力1, l_出力2, l_アダプター, (char)p_引数.Get_Phredオフセット(l_引), l_Is圧縮);
                p_引数.Set_切ったリード(l_引, l_出力1, l_出力2);
                if (中間データ置き場.A_Is有効)
                {
                    // 元の入力はもう読まないので、置き場から外す (ディスク上の入力は消えない)
                    中間データ置き場.V_削除(l_順リード);
                    中間データ置き場.V_削除(l_逆リード);
                }

                var (l_10, l_50, l_90) = l_集計.Get_切った長さの分位();
                Logger.V_出力(メッセージID.アダプターを切った, FormattableString.Invariant($"lib{l_引 + 1}"), l_割合 * 100D, l_名前, l_集計.A_切った組数, l_集計.A_総組数, l_集計.A_捨てた組数, l_10, l_50, l_90);
                var l_切った割合 = l_集計.A_総組数 == 0 ? 0D : (double)(l_集計.A_切った組数 + l_集計.A_捨てた組数) / l_集計.A_総組数;
                if (l_切った割合 < l_割合 * C_切りが少ないとみなす比)
                {
                    Logger.V_出力(メッセージID.アダプターの切りが少ない, FormattableString.Invariant($"lib{l_引 + 1}"), l_割合 * 100D, l_名前, l_切った割合 * 100D);
                }

                if (l_集計.A_切った組数 > 0 && p_引数.A_クオリティカットオフ <= 0)
                {
                    Logger.V_出力(メッセージID.重なる組を二重に数える, FormattableString.Invariant($"lib{l_引 + 1}"));
                }
            }
        }

        /// <summary>
        /// 1 組のリードを切る長さ (両方をこの長さに切る。0 ならアダプター二量体)
        /// </summary>
        /// <param name="p_順リード">R1 の塩基列</param>
        /// <param name="p_逆リード">R2 の塩基列</param>
        /// <param name="p_アダプター">アダプターの頭</param>
        /// <returns>切る長さ、相方で確かめられる候補がなければ null</returns>
        public static int? Get_切る長さ(string p_順リード, string p_逆リード, string p_アダプター)
        {
            var l_候補1 = Get_頭の候補(p_順リード, p_アダプター);
            var l_候補2 = Get_頭の候補(p_逆リード, p_アダプター);
            foreach (var l_長さ in l_候補1.Concat(l_候補2).Distinct().Order())
            {
                if (l_長さ > p_順リード.Length || l_長さ > p_逆リード.Length)
                {
                    continue;
                }

                if (l_長さ < C_重なりだけで確かめる最短 && !(l_候補1.Contains(l_長さ) && l_候補2.Contains(l_長さ)))
                {
                    continue;
                }

                if (Is重なる(p_順リード, p_逆リード, l_長さ))
                {
                    return l_長さ;
                }
            }

            return null;
        }

        /// <summary>
        /// アダプターの頭が始まりうる位置 (そこから先が頭と一致する。比べる長さは頭の全長と残りの長さの短いほう)
        /// </summary>
        /// <param name="p_リード">塩基列</param>
        /// <param name="p_アダプター">アダプターの頭</param>
        /// <returns>小さい順の位置</returns>
        public static List<int> Get_頭の候補(string p_リード, string p_アダプター)
        {
            List<int> l_候補群 = [];
            for (var l_位置 = 0; l_位置 + C_最短の一致 <= p_リード.Length; l_位置++)
            {
                var l_長さ = Math.Min(p_アダプター.Length, p_リード.Length - l_位置);
                var l_許す違い = l_長さ >= C_1違いを許す長さ ? 1 : 0;
                var l_違い = 0;
                for (var l_番号 = 0; l_番号 < l_長さ && l_違い <= l_許す違い; l_番号++)
                {
                    if (char.ToUpperInvariant(p_リード[l_位置 + l_番号]) != p_アダプター[l_番号])
                    {
                        l_違い++;
                    }
                }

                if (l_違い <= l_許す違い)
                {
                    l_候補群.Add(l_位置);
                }
            }

            return l_候補群;
        }

        /// <summary>
        /// R1 の先頭 p_長さ 塩基と、R2 の先頭 p_長さ 塩基の逆相補が、許す違いの中で一致するか (N は違いに数える)
        /// </summary>
        /// <param name="p_順リード">R1 の塩基列</param>
        /// <param name="p_逆リード">R2 の塩基列</param>
        /// <param name="p_長さ">重なりの長さ (挿入長)</param>
        /// <returns>一致すれば真</returns>
        public static bool Is重なる(string p_順リード, string p_逆リード, int p_長さ)
        {
            var l_許す違い = p_長さ / C_違いを許す分母;
            var l_違い = 0;
            for (var l_番号 = 0; l_番号 < p_長さ && l_違い <= l_許す違い; l_番号++)
            {
                var l_塩基 = char.ToUpperInvariant(p_順リード[l_番号]);
                if (l_塩基 == 'N' || l_塩基 != Get_相補(char.ToUpperInvariant(p_逆リード[p_長さ - 1 - l_番号])))
                {
                    l_違い++;
                }
            }

            return l_違い <= l_許す違い;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 1 ライブラリの組を読んで切り、書き出す (アダプター二量体の組は両方から捨てる)
        /// </summary>
        /// <param name="p_順リード">R1 のファイル</param>
        /// <param name="p_逆リード">R2 のファイル</param>
        /// <param name="p_出力1">切った R1 の書き出し先</param>
        /// <param name="p_出力2">切った R2 の書き出し先</param>
        /// <param name="p_アダプター">アダプターの頭</param>
        /// <param name="p_最低の品質">最低の品質の文字 (Phred オフセットそのもの)。切った組の R2 はこの品質で書く</param>
        /// <param name="p_Is圧縮">真なら gzip で書く</param>
        /// <returns>集計</returns>
        private static 切りの集計 V_切る_ライブラリ(string p_順リード, string p_逆リード, string p_出力1, string p_出力2, string p_アダプター, char p_最低の品質, bool p_Is圧縮)
        {
            using var l_読み込み1 = new FastqReader(p_順リード);
            using var l_読み込み2 = new FastqReader(p_逆リード);
            using var l_書き込み1 = new FastqWriter(p_出力1, p_Is圧縮);
            using var l_書き込み2 = new FastqWriter(p_出力2, p_Is圧縮);
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数) };
            var l_集計 = new 切りの集計();
            var l_束1 = new List<(string A_ID, string A_配列, string A_クオリティ)>(C_まとめる数);
            var l_束2 = new List<(string A_ID, string A_配列, string A_クオリティ)>(C_まとめる数);
            var l_長さ群 = new int?[C_まとめる数];
            while (l_読み込み1.Has続き() || l_読み込み2.Has続き())
            {
                Parallel.Invoke(() => V_読み込み_束(l_読み込み1, l_束1), () => V_読み込み_束(l_読み込み2, l_束2));
                var l_組数 = Math.Max(l_束1.Count, l_束2.Count);
                _ = Parallel.For(0, l_組数, l_並列, i => l_長さ群[i] = i < l_束1.Count && i < l_束2.Count ? Get_切る長さ(l_束1[i].A_配列, l_束2[i].A_配列, p_アダプター) : null);
                for (var l_番号 = 0; l_番号 < l_組数; l_番号++)
                {
                    var l_長さ = l_長さ群[l_番号];
                    l_集計.V_数える(l_長さ);
                    if (l_長さ == 0)
                    {
                        continue;
                    }

                    // 相方のない余りのリードは、そのまま書く
                    if (l_番号 < l_束1.Count)
                    {
                        V_書き込み_切って(l_書き込み1, l_束1[l_番号], l_長さ, null);
                    }

                    if (l_番号 < l_束2.Count)
                    {
                        V_書き込み_切って(l_書き込み2, l_束2[l_番号], l_長さ, l_長さ is null ? null : p_最低の品質);
                    }
                }
            }

            return l_集計;
        }

        /// <summary>
        /// 1 リードを、長さの指定があればその長さまでに切って書く
        /// </summary>
        /// <param name="p_書き込み">書き込み</param>
        /// <param name="p_レコード">リード</param>
        /// <param name="p_長さ">切る長さ、切らなければ null</param>
        /// <param name="p_品質">全塩基をこの品質で書く、元の品質のままなら null</param>
        private static void V_書き込み_切って(FastqWriter p_書き込み, (string A_ID, string A_配列, string A_クオリティ) p_レコード, int? p_長さ, char? p_品質)
        {
            var l_長さ = Math.Min(p_長さ ?? int.MaxValue, p_レコード.A_配列.Length);
            p_書き込み.V_書き込み(p_レコード.A_ID, p_レコード.A_配列[..l_長さ], p_品質 is { } l_品質 ? new string(l_品質, l_長さ) : p_レコード.A_クオリティ[..l_長さ]);
        }

        /// <summary>
        /// 束の数まで (ファイルの終わりまで) のレコードを読み込む
        /// </summary>
        /// <param name="p_読み込み">読み込み</param>
        /// <param name="p_束">読み込んだレコードの置き場 (先に空にする)</param>
        private static void V_読み込み_束(FastqReader p_読み込み, List<(string A_ID, string A_配列, string A_クオリティ)> p_束)
        {
            p_束.Clear();
            while (p_束.Count < C_まとめる数 && p_読み込み.Has続き())
            {
                p_束.Add(p_読み込み.Get_次のレコード());
            }
        }

        /// <summary>
        /// 塩基の相補 (A・C・G・T 以外は N)
        /// </summary>
        /// <param name="p_塩基">大文字の塩基</param>
        /// <returns>相補の塩基</returns>
        private static char Get_相補(char p_塩基)
        {
            return p_塩基 switch
            {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                _ => 'N',
            };
        }

        /// <summary>
        /// 切ったリードのファイル名
        /// </summary>
        /// <param name="p_ライブラリ番号">1 始まりのライブラリの番号</param>
        /// <param name="p_読み番号">1 か 2</param>
        /// <param name="p_Is圧縮">真なら .gz を付ける</param>
        /// <returns>ファイル名</returns>
        private static string Get_ファイル名(int p_ライブラリ番号, int p_読み番号, bool p_Is圧縮)
        {
            return string.Format(CultureInfo.InvariantCulture, C_ファイル名の書式, p_ライブラリ番号, p_読み番号) + (p_Is圧縮 ? C_圧縮の拡張子 : string.Empty);
        }

        #endregion

        #region 内部クラス

        /// <summary>
        /// 1 ライブラリで切った組の数と、切った長さの分布
        /// </summary>
        private sealed class 切りの集計
        {
            #region 内部変数

            /// <summary>
            /// 切った長さごとの組の数 (二量体は含まない)
            /// </summary>
            private readonly SortedDictionary<int, long> _長さの分布 = [];

            #endregion

            #region プロパティ

            /// <summary>
            /// 読んだ組の数
            /// </summary>
            public long A_総組数 { get; private set; }

            /// <summary>
            /// 切った組の数 (二量体は含まない)
            /// </summary>
            public long A_切った組数 { get; private set; }

            /// <summary>
            /// アダプター二量体として捨てた組の数
            /// </summary>
            public long A_捨てた組数 { get; private set; }

            #endregion

            #region 公開メソッド

            /// <summary>
            /// 1 組の結果を数える
            /// </summary>
            /// <param name="p_長さ">切る長さ、切らなければ null</param>
            public void V_数える(int? p_長さ)
            {
                this.A_総組数++;
                if (p_長さ is not { } l_長さ)
                {
                    return;
                }

                if (l_長さ == 0)
                {
                    this.A_捨てた組数++;
                    return;
                }

                this.A_切った組数++;
                this._長さの分布[l_長さ] = this._長さの分布.GetValueOrDefault(l_長さ) + 1;
            }

            /// <summary>
            /// 切った長さの 10・50・90% 点 (切った組がなければ 0)
            /// </summary>
            /// <returns>10・50・90% 点</returns>
            public (int A_10, int A_50, int A_90) Get_切った長さの分位()
            {
                return (this.Get_分位(0.1D), this.Get_分位(0.5D), this.Get_分位(0.9D));
            }

            #endregion

            #region 内部メソッド

            /// <summary>
            /// 切った長さの分位点
            /// </summary>
            /// <param name="p_割合">0 から 1 の割合</param>
            /// <returns>分位点の長さ、切った組がなければ 0</returns>
            private int Get_分位(double p_割合)
            {
                var l_累積 = 0L;
                foreach (var (l_長さ, l_数) in this._長さの分布)
                {
                    l_累積 += l_数;
                    if (l_累積 >= p_割合 * this.A_切った組数)
                    {
                        return l_長さ;
                    }
                }

                return 0;
            }

            #endregion
        }

        #endregion
    }
}
