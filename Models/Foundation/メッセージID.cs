namespace Tsugiki.Models.Foundation
{
    /// <summary>
    /// 画面に出す文言の識別子
    /// </summary>
    internal enum メッセージID
    {
        /// <summary>
        /// unitig を FASTA に書き出した
        /// </summary>
        Unitigを書き出した,

        /// <summary>
        /// k-mer インデックスの構築を開始した
        /// </summary>
        kmerインデックス構築開始,

        /// <summary>
        /// unitig の構築を開始した
        /// </summary>
        Unitig構築開始,

        /// <summary>
        /// リードの読み込みが完了した
        /// </summary>
        リード読込完了,

        /// <summary>
        /// リード 2 の読み込みを開始した
        /// </summary>
        リード2の読込開始,

        /// <summary>
        /// 無視した例外の見出し
        /// </summary>
        例外を無視_見出し,

        /// <summary>
        /// 例外を無視したメソッド名
        /// </summary>
        例外を無視_メソッド,

        /// <summary>
        /// 処理停止の見出し
        /// </summary>
        停止_見出し,

        /// <summary>
        /// 処理を停止したメソッド名
        /// </summary>
        停止_メソッド,

        /// <summary>
        /// 出力時刻のタイムスタンプ
        /// </summary>
        タイムスタンプ,

        /// <summary>
        /// 明示指定した Phred オフセットが推定値と一致しない
        /// </summary>
        Phred_明示指定と不一致,

        /// <summary>
        /// Phred オフセットを自動判定した
        /// </summary>
        Phred_自動判定,

        /// <summary>
        /// Phred オフセット検査の警告
        /// </summary>
        Phred_検査の警告,

        /// <summary>
        /// 混合モデルから求めた k-mer カットオフ
        /// </summary>
        kmerカットオフ_混合モデル,

        /// <summary>
        /// k-mer スペクトルの谷が不明でカットオフを決められない
        /// </summary>
        kmerカットオフ_谷が不明,

        /// <summary>
        /// スペクトルの谷から求めた k-mer カットオフ
        /// </summary>
        kmerカットオフ_スペクトル,

        /// <summary>
        /// k-mer 出現回数のヒストグラム
        /// </summary>
        kmerヒストグラム,

        /// <summary>
        /// k-mer スペクトルの谷が不明
        /// </summary>
        スペクトルの谷が不明,

        /// <summary>
        /// k-mer スペクトルの谷とピークの位置
        /// </summary>
        スペクトルの谷とピーク,

        /// <summary>
        /// ゲノムサイズとカバレッジの推定結果
        /// </summary>
        ゲノムサイズとカバレッジの推定,

        /// <summary>
        /// リード長が不明で k を自動選択できない
        /// </summary>
        k自動選択_リード長不明,

        /// <summary>
        /// リード長が短く k の自動選択に不向き
        /// </summary>
        k自動選択_リード長が短い,

        /// <summary>
        /// k を自動選択した結果
        /// </summary>
        k自動選択,

        /// <summary>
        /// 開始点となる k-mer の探索
        /// </summary>
        開始kmerの探索,

        /// <summary>
        /// 観測されたリード長
        /// </summary>
        リード長の観測値,

        /// <summary>
        /// 一時ディレクトリが既に存在する
        /// </summary>
        一時ディレクトリが既にある,

        /// <summary>
        /// 指定されたパスの確認結果
        /// </summary>
        パスの確認,

        /// <summary>
        /// 開発中で未対応の機能
        /// </summary>
        開発中,

        /// <summary>
        /// リード読み込みの進捗
        /// </summary>
        リード読込の進捗,

        /// <summary>
        /// リード 1 の読み込みを開始した
        /// </summary>
        リード1の読込開始,

        /// <summary>
        /// シングルエンドリードの読み込みを開始した
        /// </summary>
        単一リードの読込開始,

        /// <summary>
        /// リード 1 と 2 で推定 Phred オフセットが一致しない
        /// </summary>
        Phred_ファイル間で不一致,

        /// <summary>
        /// Phred オフセットを確定できなかった
        /// </summary>
        Phred_未確定,

        /// <summary>
        /// 出現した k-mer の種類数
        /// </summary>
        kmer種類数,

        /// <summary>
        /// 採用した k-mer の数
        /// </summary>
        採用kmer数,

        /// <summary>
        /// 1 回しか出ないとして門で数えの表に入れなかった k-mer の数
        /// </summary>
        門で落としたkmer数,

        /// <summary>
        /// ツールの概要説明
        /// </summary>
        概要_説明,

        /// <summary>
        /// 作者情報
        /// </summary>
        概要_バージョン,

        /// <summary>
        /// 使い方の見出し
        /// </summary>
        ヘルプ_使い方,

        /// <summary>
        /// 入力に関するヘルプ節の見出し
        /// </summary>
        ヘルプ節_入力,

        /// <summary>
        /// k-mer と品質に関するヘルプ節の見出し
        /// </summary>
        ヘルプ節_kmerと品質,

        /// <summary>
        /// 出力とその他に関するヘルプ節の見出し
        /// </summary>
        ヘルプ節_出力とその他,

        /// <summary>
        /// -1 オプションのヘルプ文
        /// </summary>
        ヘルプ_リード1,

        /// <summary>
        /// -2 オプションのヘルプ文
        /// </summary>
        ヘルプ_リード2,

        /// <summary>
        /// シングルエンドリードのパスのヘルプ文
        /// </summary>
        ヘルプ_シングル,

        /// <summary>
        /// -k オプションのヘルプ文
        /// </summary>
        ヘルプ_k長,

        /// <summary>
        /// -kc オプションのヘルプ文
        /// </summary>
        ヘルプ_kmerカットオフ,

        /// <summary>
        /// -p オプションのヘルプ文
        /// </summary>
        ヘルプ_Phred,

        /// <summary>
        /// クオリティカットオフオプションのヘルプ文
        /// </summary>
        ヘルプ_クオリティカットオフ,

        /// <summary>
        /// メモリ予算オプションのヘルプ文
        /// </summary>
        ヘルプ_メモリ予算,

        /// <summary>
        /// 一時ディレクトリオプションのヘルプ文
        /// </summary>
        ヘルプ_一時ディレクトリ,

        /// <summary>
        /// 一時ディレクトリ削除オプションのヘルプ文
        /// </summary>
        ヘルプ_一時ディレクトリ削除,

        /// <summary>
        /// スレッド数オプションのヘルプ文
        /// </summary>
        ヘルプ_スレッド数,

        /// <summary>
        /// 言語オプションのヘルプ文
        /// </summary>
        ヘルプ_言語,

        /// <summary>
        /// バージョンオプションのヘルプ文
        /// </summary>
        ヘルプ_バージョン,

        /// <summary>
        /// ヘルプオプション自体のヘルプ文
        /// </summary>
        ヘルプ_ヘルプ,

        /// <summary>
        /// オンメモリオプションのヘルプ文
        /// </summary>
        ヘルプ_オンメモリ,

        /// <summary>
        /// 分岐の無い閉路を検出したことを示す文言
        /// </summary>
        分岐のない閉路,

        /// <summary>
        /// ログ水準オプションのヘルプ文
        /// </summary>
        ヘルプ_ログ水準,

        /// <summary>
        /// メモリの上限オプションのヘルプ文
        /// </summary>
        ヘルプ_メモリ上限,

        /// <summary>
        /// GC のヒープの上限を掛けたことを示す文言
        /// </summary>
        メモリ上限を掛けた,

        /// <summary>
        /// GC のヒープの上限を掛けられなかったことを示す警告
        /// </summary>
        メモリ上限を掛けられなかった,

        /// <summary>
        /// GC のヒープの上限の下でメモリが足りなくなったことを示すエラー
        /// </summary>
        メモリ上限で足りなかった,

        /// <summary>
        /// k-mer カットオフを適用した
        /// </summary>
        kmerカットオフ適用,

        /// <summary>
        /// リードの深さの間引きオプションのヘルプ文
        /// </summary>
        ヘルプ_間引き深さ,

        /// <summary>
        /// リードを深さに合わせて間引いた
        /// </summary>
        深さを間引いた,

        /// <summary>
        /// 1 回しか出ない k-mer が少なく、カットオフを下限まで下げた
        /// </summary>
        kmerカットオフ_誤りが少ない,

        /// <summary>
        /// 環状と判定した contig の数
        /// </summary>
        環状と判定,

        /// <summary>
        /// 環に見えたが末端反復のある線状と判定した
        /// </summary>
        末端反復と判定,

        /// <summary>
        /// 環に見えたが一点で切れる線状と判定した
        /// </summary>
        末端で切った,

        /// <summary>
        /// 環に閉じるが端の積み上がりが末端反復に合わず判定を保留した
        /// </summary>
        環の判定保留,

        /// <summary>
        /// 読み誤りの短い枝を刈った
        /// </summary>
        先端を刈った,

        /// <summary>
        /// 読み誤りとみられる泡の浅い側を消した
        /// </summary>
        泡を潰した,

        /// <summary>
        /// アダプターの読み抜けが多い
        /// </summary>
        アダプターの読み抜け,

        /// <summary>
        /// 1 つの要で繋がった 2 つの輪 (8 の字) を、要を付けた 2 本に分けた
        /// </summary>
        八の字を分けた,

        /// <summary>
        /// 環に閉じるが継ぎ目に短い枝があり、端の積み上がりもないため判定を保留した
        /// </summary>
        継ぎ目に枝があり保留,

        /// <summary>
        /// 分子の端が残らないライブラリで、積み上がりのない環を環状と書かずに保留した
        /// </summary>
        端の消えるライブラリで保留,

        /// <summary>
        /// Tn5 (Nextera) で作ったライブラリとみられる
        /// </summary>
        Tn5のライブラリ,

        /// <summary>
        /// アダプターを切るかどうかのオプションのヘルプ文
        /// </summary>
        ヘルプ_アダプター切り,

        /// <summary>
        /// アダプターを切った
        /// </summary>
        アダプターを切った,

        /// <summary>
        /// 頭を含むリードの割合に比べて、切った対が少ない
        /// </summary>
        アダプターの切りが少ない,

        /// <summary>
        /// -q 0 のため、アダプターを切った組の R2 を k-mer の数えから外せない
        /// </summary>
        重なる組を二重に数える,

        /// <summary>
        /// 環に見えたが、深さの段差から末端反復のある線状と判定した
        /// </summary>
        末端反復を深さで判定,

        /// <summary>
        /// 本体と繋がらず浅い配列に混入の疑いの印を付けた
        /// </summary>
        混入の疑い,

        /// <summary>
        /// リードの最も多い成分が最も長い成分ではない
        /// </summary>
        本体が最長でない,

        /// <summary>
        /// 本体と繋がらず深い成分がある
        /// </summary>
        深い別成分,

        /// <summary>
        /// 本体の成分が全体の半分に満たず、混入の判定を見送った
        /// </summary>
        混入の判定を見送った,

        /// <summary>
        /// 本体と深さの近い独立した成分を本体グループにまとめた
        /// </summary>
        本体グループ,

        /// <summary>
        /// 本体と深さの近い成分が多すぎて、本体グループを作らなかった
        /// </summary>
        本体グループが多すぎる,

        /// <summary>
        /// 宿主らしい背景より深い少数派へ本体を移した
        /// </summary>
        背景から本体を移した,

        /// <summary>
        /// 宿主らしい背景だけで、深い少数派がなかった
        /// </summary>
        背景だけ,
    }
}
