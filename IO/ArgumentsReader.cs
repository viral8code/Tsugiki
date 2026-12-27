using Tsugiki.Commons;
using Tsugiki.Models.Foundation;

namespace Tsugiki.IO
{
    /// <summary>
    /// コマンドライン引数を読んで実行時引数にする
    /// </summary>
    internal class ArgumentsReader
    {
        #region 定数

        /// <summary>
        /// リードのパスを指定していないときのメッセージ
        /// </summary>
        private const string C_リードパス未指定メッセージ = "Please set read path";

        /// <summary>
        /// -1 と -2 のライブラリの数が揃っていないときのメッセージ
        /// </summary>
        private const string C_ペアライブラリ数不一致メッセージ = "-1 and -2 must list the same number of comma-separated libraries";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// コマンドライン引数を解釈して実行時引数を返す
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <returns>実行時引数</returns>
        public static Parameters Get_実行時引数(string[] p_引数列)
        {
            var l_引数 = new Parameters();
            HashSet<string> l_指定済み = [];
            var l_位置 = 0;
            var l_キー = string.Empty;
            try
            {
                while (l_位置 < p_引数列.Length)
                {
                    l_キー = p_引数列[l_位置++];
                    _ = l_指定済み.Add(l_キー);
                    switch (l_キー)
                    {
                        case Consts.引数キー.リード1のパス:
                            l_引数.A_順リードのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.リード2のパス:
                            l_引数.A_逆リードのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.シングルのパス:
                            l_引数.A_シングルのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.長リードのパス:
                            l_引数.A_長リードのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.k長:
                            l_引数.Set_指定k長(int.Parse(Get_値(p_引数列, l_位置++)));
                            break;
                        case Consts.引数キー.kmerカットオフ:
                            l_引数.A_kmerカットオフ = ulong.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.Phredオフセット:
                            l_引数.A_Phredオフセット = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.クオリティカットオフ:
                            l_引数.A_クオリティカットオフ = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.間引き深さ:
                            l_引数.A_間引き深さ = ulong.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.メモリ予算:
                            l_引数.A_メモリ予算 = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.メモリ上限:
                            l_引数.A_メモリ上限 = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.一時ディレクトリ削除:
                            l_引数.A_Is一時ディレクトリ削除 = true;
                            break;
                        case Consts.引数キー.一時ディレクトリ:
                            l_引数.A_一時ディレクトリ = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.スレッド数:
                            l_引数.A_スレッド数 = int.Parse(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.ヘルプ:
                            l_引数.A_Isヘルプモード = true;
                            break;
                        case Consts.引数キー.バージョン:
                            l_引数.A_Isバージョンモード = true;
                            break;
                        case Consts.引数キー.言語:
                            l_引数.A_言語 = Get_言語(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.オンメモリ:
                            l_引数.A_Isオンメモリ = true;
                            break;
                        case Consts.引数キー.ログ水準:
                            l_引数.A_ログ水準 = Get_ログ水準(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.アダプター切り:
                            l_引数.A_アダプター切り = Get_アダプター切り(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.アンプリコン:
                            l_引数.A_アンプリコン扱い = Get_アンプリコン扱い(Get_値(p_引数列, l_位置++));
                            break;
                        case Consts.引数キー.プライマー:
                            l_引数.A_プライマーのパス = Get_値(p_引数列, l_位置++);
                            break;
                        case Consts.引数キー.変異の書き方:
                            l_引数.A_変異の書き方 = Get_変異の書き方(Get_値(p_引数列, l_位置++));
                            break;
                        default:
                            throw new ArgumentException($"Unknown argument: {l_キー}");
                    }
                }
            }
            catch (Exception l_例外) when (l_例外 is FormatException or OverflowException)
            {
                throw new ArgumentException($"{l_キー}: \"{p_引数列[l_位置 - 1]}\" is not a valid integer", l_例外);
            }

            if (l_引数.A_Isヘルプモード || l_引数.A_Isバージョンモード)
            {
                return l_引数;
            }

            if (l_引数.A_順リードの指定数 == 0 && l_引数.A_Has逆リードの指定)
            {
                l_引数.A_順リードのパス = l_引数.A_逆リードのパス;
                l_引数.A_逆リードのパス = string.Empty;
            }

            if (l_引数.A_ライブラリ数 == 0 && l_引数.A_長リードのパス.Length == 0)
            {
                throw new ArgumentException(C_リードパス未指定メッセージ);
            }

            if (!l_引数.A_Isライブラリ数が一致)
            {
                throw new ArgumentException(C_ペアライブラリ数不一致メッセージ);
            }

            if (Get_相反する指定(l_指定済み, l_引数) is { } l_理由)
            {
                throw new ArgumentException(l_理由);
            }

            if (!l_指定済み.Contains(Consts.引数キー.メモリ予算))
            {
                l_引数.Set_メモリ上限からのメモリ予算();
            }

            return l_引数;
        }

        /// <summary>
        /// 一緒に使えない指定の組を調べる
        /// </summary>
        /// <param name="p_指定済み">指定されたキー</param>
        /// <param name="p_引数">解釈した実行時引数</param>
        /// <returns>相反する理由、なければ null</returns>
        public static string? Get_相反する指定(IReadOnlySet<string> p_指定済み, Parameters p_引数)
        {
            if (p_引数.A_プライマーのパス.Length > 0 && p_引数.A_長リードのパス.Length == 0)
            {
                return $"{Consts.引数キー.プライマー} is only used with {Consts.引数キー.長リードのパス}";
            }

            if (p_引数.A_プライマーのパス.Length > 0 && p_引数.A_アンプリコン扱い == アンプリコン扱い.しない)
            {
                return $"{Consts.引数キー.プライマー} cannot be used with {Consts.引数キー.アンプリコン} {Consts.アダプター切り名.しない}";
            }

            if (p_指定済み.Contains(Consts.引数キー.オンメモリ) && p_指定済み.Contains(Consts.引数キー.メモリ予算))
            {
                return $"{Consts.引数キー.オンメモリ} and {Consts.引数キー.メモリ予算} cannot be used together: {Consts.引数キー.オンメモリ} keeps every k-mer counting run in memory, so the budget would only set the size of each counting pass and would not cap total memory";
            }

            if (p_引数.A_メモリ上限バイト数 is { } l_上限 && p_指定済み.Contains(Consts.引数キー.メモリ予算) && p_引数.A_メモリ予算バイト数 >= l_上限)
            {
                return $"{Consts.引数キー.メモリ予算} must be smaller than {Consts.引数キー.メモリ上限}: the k-mer counting budget is part of the memory under the limit";
            }

            return null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// キーに続く値を返す
        /// </summary>
        /// <param name="p_引数列">コマンドライン引数</param>
        /// <param name="p_位置">値の位置</param>
        /// <returns>値</returns>
        private static string Get_値(string[] p_引数列, int p_位置)
        {
            return p_位置 < p_引数列.Length ? p_引数列[p_位置] : throw new ArgumentException($"{p_引数列[p_位置 - 1]} needs a value");
        }

        /// <summary>
        /// -lang の綴りを言語にする
        /// </summary>
        /// <param name="p_言語名">-lang に書かれた綴り</param>
        /// <returns>言語</returns>
        private static 言語 Get_言語(string p_言語名)
        {
            return p_言語名 switch
            {
                Consts.言語名.日本語 => 言語.日本語,
                Consts.言語名.英語 => 言語.英語,
                Consts.言語名.中国語 => 言語.中国語,
                _ => throw new ArgumentException($"Unknown language \"{p_言語名}\": expected one of {Consts.言語名.日本語}, {Consts.言語名.英語}, {Consts.言語名.中国語}"),
            };
        }

        /// <summary>
        /// -amp の綴りをアンプリコンの扱いにする
        /// </summary>
        /// <param name="p_名前">綴り</param>
        /// <returns>アンプリコンの扱い</returns>
        private static アンプリコン扱い Get_アンプリコン扱い(string p_名前)
        {
            return p_名前 switch
            {
                Consts.アダプター切り名.自動 => アンプリコン扱い.自動,
                Consts.アダプター切り名.常に => アンプリコン扱い.常に,
                Consts.アダプター切り名.しない => アンプリコン扱い.しない,
                _ => throw new ArgumentException($"Unknown amplicon mode \"{p_名前}\": expected one of {Consts.アダプター切り名.自動}, {Consts.アダプター切り名.常に}, {Consts.アダプター切り名.しない}"),
            };
        }

        /// <summary>
        /// -at の綴りをアダプターの切り方にする
        /// </summary>
        /// <param name="p_名前">-at の値</param>
        /// <returns>アダプターの切り方</returns>
        private static アダプター切り Get_アダプター切り(string p_名前)
        {
            return p_名前 switch
            {
                Consts.アダプター切り名.自動 => アダプター切り.自動,
                Consts.アダプター切り名.常に => アダプター切り.常に,
                Consts.アダプター切り名.しない => アダプター切り.しない,
                _ => throw new ArgumentException($"Unknown adapter trimming mode \"{p_名前}\": expected one of {Consts.アダプター切り名.自動}, {Consts.アダプター切り名.常に}, {Consts.アダプター切り名.しない}"),
            };
        }

        /// <summary>
        /// -vm の綴りを少数派の違いの書き方にする
        /// </summary>
        /// <param name="p_名前">-vm の値</param>
        /// <returns>書き方</returns>
        private static 変異の書き方 Get_変異の書き方(string p_名前)
        {
            return p_名前 switch
            {
                Consts.変異の書き方名.通す => 変異の書き方.通す,
                Consts.変異の書き方名.切る => 変異の書き方.切る,
                _ => throw new ArgumentException($"Unknown minor variant mode \"{p_名前}\": expected one of {Consts.変異の書き方名.通す}, {Consts.変異の書き方名.切る}"),
            };
        }

        /// <summary>
        /// -log の綴りをログ水準にする
        /// </summary>
        /// <param name="p_水準名">-log に書かれた綴り</param>
        /// <returns>ログ水準</returns>
        private static ログ水準 Get_ログ水準(string p_水準名)
        {
            return p_水準名 switch
            {
                Consts.ログ水準名.最小 => ログ水準.最小,
                Consts.ログ水準名.標準 => ログ水準.標準,
                Consts.ログ水準名.詳細 => ログ水準.詳細,
                _ => throw new ArgumentException($"Unknown log level \"{p_水準名}\": expected one of {Consts.ログ水準名.最小}, {Consts.ログ水準名.標準}, {Consts.ログ水準名.詳細}"),
            };
        }

        #endregion
    }
}
