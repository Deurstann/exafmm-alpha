#include <iomanip>  // 出力フォーマット (std::fixed, std::setprecision)

// ---- added from here -------

// Fortranの 'value' モジュールに対応する構造体
// Box1とBox2は、周期境界条件の処理に使用される箱の寸法を格納します。
struct Value {
    std::vector<double> Box1; // 箱の各次元の半分 (例: Lx/2, Ly/2, Lz/2)
    std::vector<double> Box2; // 箱の各次元の全体 (例: Lx, Ly, Lz)

    // コンストラクタ: サイズ3でベクトルを初期化
    Value() : Box1(3), Box2(3) {}
};

// 値を保持するためのグローバル変数（またはEvaluatorのスタティックメンバ）
Value global_value; 
double global_trans_fmm_box;     // 2piへの領域変換
int global_npl = 0;              // ガウス・ルジャンドル求積点の数
int global_njm = 0;              // 鏡像を含む計算領域の数
std::vector<double> global_xx2;  // ガウス・ルジャンドル求積の重み
std::vector<double> global_ww2;  // ガウス・ルジャンドル求積の重み

extern "C" {
    // Fortranから呼び出すための関数
    //void set_box_values_cpp(double* b1, double* b2) {
    //void set_box_values_cpp(double* b1, double* b2, double* trans_fmm) {
    void set_box_values_cpp(double* b1, double* b2, double* trans_fmm,
                            int* npl, int* njm, double* xx2, double* ww2) {

        // 1. Box寸法のコピー
        for(int i=0; i<3; ++i) {
            global_value.Box1[i] = b1[i];
            global_value.Box2[i] = b2[i];
        }
        // ★追加：ポインタ経由で値を受け取る
        global_trans_fmm_box = *trans_fmm;

       // 2. 整数値（npl, njm）のコピー
        global_npl = *npl;
        global_njm = *njm;

        // 3. 配列（xx2, ww2）のコピー
        // nplのサイズに基づいて vector をリサイズし、内容をコピーします
        global_xx2.assign(xx2, xx2 + global_npl);
        global_ww2.assign(ww2, ww2 + global_npl);

        // デバッグ確認
        //std::cout << "--- Received from Fortran ---" << std::endl;
        //std::cout << "Box1[0] set to: " << global_value.Box1[0] << std::endl;
        //std::cout << "Box1[1] set to: " << global_value.Box1[1] << std::endl;
        //std::cout << "Box1[2] set to: " << global_value.Box1[2] << std::endl;
        //std::cout << "Box2[0] set to: " << global_value.Box2[0] << std::endl;
        //std::cout << "Box2[1] set to: " << global_value.Box2[1] << std::endl;
        //std::cout << "Box2[2] set to: " << global_value.Box2[2] << std::endl;
        //std::cout << "trans_fmm_box : " 
        //  << std::fixed << std::setprecision(15) << global_trans_fmm_box 
        //  << std::endl;
        //std::cout << "trans_fmm_box : " << global_trans_fmm_box << std::endl;
        //std::cout << "npl : " << global_npl << ", njm : " << global_njm << std::endl;
        //if (global_npl > 0) {
        //    std::cout << "xx2[0] : " << global_xx2[0] << ", ww2[0] : " << global_ww2[0] << std::endl;
        //}
    }
}

// 周期境界条件が適用されるかどうかを示すグローバル変数 (Fortranのbnd配列に対応)
std::vector<bool> bnd(3); // bnd[0]: x方向, bnd[1]: y方向, bnd[2]: z方向

// 関数の前方宣言
// これにより、定義順序に関わらず関数を呼び出すことができます。
void adjacentPoints(const std::vector<std::vector<double>>& ss, int i_fortran,
                    std::vector<double>& sm, std::vector<double>& si, std::vector<double>& sp,
                    const Value& value, const std::vector<std::vector<int>>& cn);

/**
 * @brief 隣接する点の座標を決定します。
 *
 * 現在の点 `si`、前の点 `sm`、次の点 `sp` の座標を計算します。
 * 周期境界条件および固体境界条件を処理します。
 *
 * @param ss 全てのソース点の座標 (ss[点インデックス][座標インデックス])。
 * @param i_fortran 現在の点のFortran形式の1-basedインデックス。
 * @param sm 前の点の座標 (出力)。
 * @param si 現在の点の座標 (出力)。
 * @param sp 次の点の座標 (出力)。
 * @param value 境界箱の寸法を含む構造体。
 * @param cn 接続性情報 (cn[点インデックス][0]:前点, cn[点インデックス][1]:次点)。
 */
void adjacentPoints(const std::vector<std::vector<double>>& ss, int i_fortran,
                    std::vector<double>& sm, std::vector<double>& si, std::vector<double>& sp,
                    const Value& value, const std::vector<std::vector<int>>& cn) {
    // Fortranの 'i' は1-basedなので、C++の0-basedインデックスに変換します。
    int i = i_fortran - 1;

    // sm, si, sp を3要素のベクトルとして初期化します。
    sm.assign(3, 0.0);
    si.assign(3, 0.0);
    sp.assign(3, 0.0);

    // si(1:3) = ss(1:3,i) -> 現在の点の座標をコピー
    for (int k = 0; k < 3; ++k) {
        si[k] = ss[i][k];
    }

    // sm (前の点) のロジック
    // Fortranの cn(1,i) は C++の cn[i][0] に対応します。
    if (cn[i][0] < 0) { // 点が固体境界上にある場合
        if (std::abs(cn[i][0]) <= 3) {
            int j_dim = -cn[i][0]; // 反射する次元 (1, 2, または 3)
            // sm(1:3) = ss(1:3,cn(2,i))
            // Fortranの cn(2,i) は C++の cn[i][1] に対応します (反射前の点のインデックス)。
            int prev_point_idx = cn[i][1] - 1; // 0-basedに変換
            for (int k = 0; k < 3; ++k) {
                sm[k] = ss[prev_point_idx][k];
            }

            // 周期境界条件による変換 (固体境界の場合も適用される可能性あり)
            // where(abs(sm-si)>value%Box1) sm = sm-sign(value%Box2,sm-si)
            for (int k = 0; k < 3; ++k) {
                if (std::abs(sm[k] - si[k]) > value.Box1[k]) {
                    sm[k] = sm[k] - std::copysign(value.Box2[k], sm[k] - si[k]);
                }
            }
            // 固体境界での反射
            // sm(j) = -sm(j)+sign(value%Box2(j),sm(j))
            sm[j_dim - 1] = -sm[j_dim - 1] + std::copysign(value.Box2[j_dim - 1], sm[j_dim - 1]);
        }
    } else { // 点が固体境界上にない場合 (通常の接続または周期境界)
        // sm(1:3) = ss(1:3,cn(1,i))
        int prev_point_idx = cn[i][0] - 1; // 0-basedに変換
        for (int k = 0; k < 3; ++k) {
            sm[k] = ss[prev_point_idx][k];
        }
        // 周期境界条件による変換
        // where(abs(sm-si)>value%Box1) sm = sm-sign(value%Box2,sm-si)
        for (int k = 0; k < 3; ++k) {
            if (std::abs(sm[k] - si[k]) > value.Box1[k]) {
                sm[k] = sm[k] - std::copysign(value.Box2[k], sm[k] - si[k]);
            }
        }
    }

    // sp (次の点) のロジック
    // Fortranの cn(2,i) は C++の cn[i][1] に対応します。
    if (cn[i][1] < 0) { // 点が固体境界上にある場合
        if (std::abs(cn[i][1]) <= 3) {
            int j_dim = -cn[i][1]; // 反射する次元 (1, 2, または 3)
            // sp(1:3) = ss(1:3,cn(1,i))
            // Fortranの cn(1,i) は C++の cn[i][0] に対応します (反射後の点のインデックス)。
            int next_point_idx = cn[i][0] - 1; // 0-basedに変換
            for (int k = 0; k < 3; ++k) {
                sp[k] = ss[next_point_idx][k];
            }

            // 周期境界条件による変換
            // where(abs(sp-si)>value%Box1) sp = sp-sign(value%Box2,sp-si)
            for (int k = 0; k < 3; ++k) {
                if (std::abs(sp[k] - si[k]) > value.Box1[k]) {
                    sp[k] = sp[k] - std::copysign(value.Box2[k], sp[k] - si[k]);
                }
            }
            // 固体境界での反射
            // sp(j) = -sp(j)+sign(value%Box2(j),sp(j))
            sp[j_dim - 1] = -sp[j_dim - 1] + std::copysign(value.Box2[j_dim - 1], sp[j_dim - 1]);
        }
    } else { // 点が固体境界上にない場合
        // sp(1:3) = ss(1:3,cn(2,i))
        int next_point_idx = cn[i][1] - 1; // 0-basedに変換
        for (int k = 0; k < 3; ++k) {
            sp[k] = ss[next_point_idx][k];
        }
        // 周期境界条件による変換
        // where(abs(sp-si)>value%Box1) sp = sp-sign(value%Box2,sp-si)
        for (int k = 0; k < 3; ++k) {
            if (std::abs(sp[k] - si[k]) > value.Box1[k]) {
                sp[k] = sp[k] - std::copysign(value.Box2[k], sp[k] - si[k]);
            }
        }
    }
}


/**
 * @brief 鏡像渦を生成し sourceHost に追加する
 * * @param base_x, base_y, base_z: 元の座標
 * @param base_gx, base_gy, base_gz: 元の重み(渦強さ)
 * @param misc: 4番目のソース値 (B->SRC[3])
 * @param trans_fmm_box: 変換係数 (通常 1.0)
 * @param sgn: 反射時の座標符号 (3要素の配列)
 * @param value: Box寸法を含む構造体
 * @param bnd: 境界条件フラグ (false が Fortran の Sld に相当)
 * @param sourceHost: 出力先のバッファ
 */
void addMirroredPoints(double base_x, double base_y, double base_z,
                       double base_gx, double base_gy, double base_gz,
                       double misc, double trans_fmm_box, const double sgn[3],
                       const Value& value, const std::vector<bool>& bnd,
                       std::vector<real>& sourceHost) {
    
    // global_njm が 1 なら何もしない
    if (global_njm == 1) return;

    double xj[3] = {base_x, base_y, base_z};
    double gj[3] = {base_gx, base_gy, base_gz};

    // --- Face (面) に対する鏡像 ---
    for (int j1 = 0; j1 < 3; ++j1) {
        int j2 = (j1 + 1) % 3;
        int j3 = (j1 + 2) % 3;

        if (!bnd[j1]) { // Sld (固体境界) の場合
            // 2方向 (+/-) に鏡像を作成
            double shifts[2] = {value.Box2[j1] * trans_fmm_box, -value.Box2[j1] * trans_fmm_box};
            
            for (double shift : shifts) {
                // 鏡像用の変数を初期化
                double txj[3] = {0.0, 0.0, 0.0};
                double tgj[3] = {0.0, 0.0, 0.0};
                //double txj[3], tgj[3];
                txj[j1] = xj[j1] * sgn[j1] + shift;
                txj[j2] = xj[j2];
                txj[j3] = xj[j3];

                tgj[j1] =  gj[j1];   // 法線方向成分はそのまま
                tgj[j2] = -gj[j2];   // 接線方向成分は反転
                tgj[j3] = -gj[j3];

                sourceHost.insert(sourceHost.end(), {txj[0], txj[1], txj[2], tgj[0], tgj[1], tgj[2], misc});
            }

            // --- Side (辺) に対する鏡像 (j1 と j2 が共に Sld の場合) ---
            if (!bnd[j2]) {
                double shifts1[4] = {value.Box2[j1], -value.Box2[j1], value.Box2[j1], -value.Box2[j1]};
                double shifts2[4] = {value.Box2[j2], value.Box2[j2], -value.Box2[j2], -value.Box2[j2]};

                for (int k = 0; k < 4; ++k) {
                    double txj[3], tgj[3];
                    txj[j1] = xj[j1] * sgn[j1] + shifts1[k] * trans_fmm_box;
                    txj[j2] = xj[j2] * sgn[j2] + shifts2[k] * trans_fmm_box;
                    txj[j3] = xj[j3];

                    tgj[j1] = -gj[j1];
                    tgj[j2] = -gj[j2];
                    tgj[j3] =  gj[j3];

                    sourceHost.insert(sourceHost.end(), {txj[0], txj[1], txj[2], tgj[0], tgj[1], tgj[2], misc});
                }
            }
        }
    }

    // --- Vertex (頂点) に対する鏡像 (全次元が Sld の場合) ---
    if (!bnd[0] && !bnd[1] && !bnd[2]) {
        for (int sx = -1; sx <= 1; sx += 2) {
            for (int sy = -1; sy <= 1; sy += 2) {
                for (int sz = -1; sz <= 1; sz += 2) {
                    double txj[3] = {
                        xj[0] * sgn[0] + sx * value.Box2[0] * trans_fmm_box,
                        xj[1] * sgn[1] + sy * value.Box2[1] * trans_fmm_box,
                        xj[2] * sgn[2] + sz * value.Box2[2] * trans_fmm_box
                    };
                    // 頂点反射では強さは元のまま (全成分が2回ずつ反転するため)
                    sourceHost.insert(sourceHost.end(), {txj[0], txj[1], txj[2], gj[0], gj[1], gj[2], misc});
                }
            }
        }
    }
}

// ---- added to here -------

// --- added from here ---
//void Evaluator::setSourceBody() {                               // Set source buffer for bodies
void Evaluator::setSourceBody8pMirror() {                               // Set source buffer for bodies
  startTimer("Set sourceB  ");                                  // Start timer

    int njm = global_njm;   // 鏡像を含めた計算領域の数
    //int npl = 8;   // ガウス・ルジャンドル求積点の数 (Fortranの npl)
    int npl = global_npl;   // ガウス・ルジャンドル求積点の数 (Fortranの npl)
    //std::cout << "npl " << npl << std::endl;
    //int nir = 100;  // セグメントの数 (Fortranの nir)
    // evalP2P で sourceSize[CJ] に代入した値 (CJ->NLEAF * 8 * 9 など) を合計
    int nir = 0;
    for( M_iter M=sourceSize.begin(); M!=sourceSize.end(); ++M ) {// Loop over source map
      CJ = M->first;                                              //  Set source cell
      nir += M->second;
    }                                                             // End loop over source map
    nir = nir/(npl*njm);
    //nir = nir/(npl);
    //std::cout << "FMM nir mirror " << nir << std::endl;
    int np = nir;  // 現時点では、総点数 (np) が総セグメント数 (nir) と等しいと仮定します。

    // 周期境界条件の初期化 (例: x方向は周期的、y,z方向は固体壁)
    //bnd[0] = true;  // x方向
    //bnd[1] = false;  // y方向
    //bnd[2] = false; // z方向
    // これを簡単に書くと下記。IMAGEDIM[i] == 1 なら true, 1でなければ false という内容。
    for (int i = 0; i < 3; ++i) {
        bnd[i] = (IMAGEDIM[i] == 1);
    }

    // value 構造体の初期化
    Value value;
    //value.Box1 = {0.00628, 0.0005, 0.0005};   // 例: 箱の半分の寸法
    //value.Box2 = {0.01256, 0.001, 0.001}; // 例: 箱の全体の寸法
    value.Box1 = {global_value.Box1[0], global_value.Box1[1], global_value.Box1[2]};   // 例: 箱の半分の寸法
    value.Box2 = {global_value.Box2[0], global_value.Box2[1], global_value.Box2[2]}; // 例: 箱の全体の寸法
    double trans_fmm_box = global_trans_fmm_box;

    // ss, cn は evaluator.h でグローバル変数として読み込まれている
    // ss (ソース点, Fortranの ss(3,npmax) に対応)
    // C++では ss[点インデックス][座標インデックス]
    // cn (接続性, Fortranの cn(2,npmax) に対応)
    // C++では cn[点インデックス][タイプインデックス]

    //std::ofstream outfile_ss("ss_input_m.txt");
    //if (!outfile_ss.is_open()) {
    //    std::cerr << "エラー: ss_input_m.txt を開けませんでした。" << std::endl;
    //} else {
    //    outfile_ss << std::fixed << std::setprecision(15); 
    //    for (size_t i = 0; i < ss.size(); ++i) { 
    //       // outfile_ss << ss[i][0] << " " << ss[i][1] << " " << ss[i][2] << std::endl;
    //        outfile_ss << ss[i][0] << " " << ss[i][1] << " " << ss[i][2] << " " << cn[i][0] << " " << cn[i][1] << std::endl;
    //    }
    //    outfile_ss.close();
    //    std::cout << "ss を ss_input_m.txt に書き込みました。" << std::endl;
    //}



    // --- xx2, ww2 の取得 ---
    // ガウス積分のノード(xx2)と重み(ww2)の定義 (npl=8)
    //const double xx2[8] = {
    //    -0.96028985647228249, -0.79666647739676466, -0.52553240990292349, -0.18343464251973923,
    //     0.18343464251973923,  0.52553240990292349,  0.79666647739676466,  0.96028985647228249
    //};
    //const double ww2[8] = {
    //    0.10122853635344867, 0.22238103446972909, 0.31370664588399411, 0.36268378337504503,
    //    0.36268378337504503, 0.31370664588399411, 0.22238103446972909, 0.10122853635344867
    //};
    const std::vector<double>& xx2 = global_xx2;
    const std::vector<double>& ww2 = global_ww2;
    //std::cout << "xx2[0] " << xx2[0] << std::endl;


    int k_skipped_segments = 0; // Fortranの k に対応 (スキップされたセグメントの数)

// --- added to here ---


  for( M_iter M=sourceSize.begin(); M!=sourceSize.end(); ++M ) {// Loop over source map
    CJ = M->first;                                              //  Set source cell
   // GPUバッファ内でのこのセルの開始位置を記録
    sourceBegin[CJ] = sourceHost.size() / 7;                    //  Key : iterator, Value : offset of source leafs

    int actual_points_in_cell = 0; // このセルで実際に生成された点数をカウント

    for( B_iter B=CJ->LEAF; B!=CJ->LEAF+CJ->NLEAF; ++B ) {      //  Loop over leafs in source cell

// --- added from here ---

          // ★最重要：元のインデックスを取得
          int idx = B->IBODY;

          std::vector<double> sjm(3), sj(3), sjp(3);
          // 隣接点取得 (j_idx+1 で Fortran 1-based に合わせる)
          // 注: ss, value, cn, bnd は Evaluator のメンバ変数またはグローバルと想定
          //adjacentPoints(ss, j_idx + 1, sjm, sj, sjp, value, cn);
          adjacentPoints(ss, idx + 1, sjm, sj, sjp, value, cn);

          // if(cn(2,j)<0) then
          // Fortranの cn(2,j) は C++の cn[j_idx][1] に対応します。
          //if (cn[j_idx][1] < 0) {
          if (cn[idx][1] < 0) {
              k_skipped_segments++; // セグメントをスキップ
          } else {
              // do i=1,npl
              for (int i = 0; i < npl; ++i) {

                  // xa, ya, za はセグメントの半分長さを表します。
                  double xa = 0.5 * (sjp[0] - sj[0]);
                  double ya = 0.5 * (sjp[1] - sj[1]);
                  double za = 0.5 * (sjp[2] - sj[2]);

                  // 標準区間 [-1, 1] の求積点 xx2[i] を物理座標に線形マッピング
                  double xx1 = xa * (xx2[i] + 1.0) + sj[0];
                  double yy1 = ya * (xx2[i] + 1.0) + sj[1];
                  double zz1 = za * (xx2[i] + 1.0) + sj[2];

                  // 周期境界条件を使用してxj点を変換
                  double current_xj, current_yj, current_zj;
                  double current_gxj, current_gyj, current_gzj;

                  if (bnd[0]) { // x-次元
                      if (std::abs(xx1) > value.Box1[0]) {
                          current_xj = xx1 - std::copysign(value.Box2[0], xx1);
                      } else {
                          current_xj = xx1;
                      }
                  } else {
                      current_xj = xx1;
                  }

                  if (bnd[1]) { // y-次元
                      if (std::abs(yy1) > value.Box1[1]) {
                          current_yj = yy1 - std::copysign(value.Box2[1], yy1);
                      } else {
                          current_yj = yy1;
                      }
                  } else {
                      current_yj = yy1;
                  }

                  if (bnd[2]) { // z-次元
                      if (std::abs(zz1) > value.Box1[2]) {
                          current_zj = zz1 - std::copysign(value.Box2[2], zz1);
                      } else {
                          current_zj = zz1;
                      }
                  } else {
                      current_zj = zz1;
                  }

                  current_gxj = -ww2[i] * xa;
                  current_gyj = -ww2[i] * ya;
                  current_gzj = -ww2[i] * za;

                  current_xj = current_xj   * trans_fmm_box;
                  current_yj = current_yj   * trans_fmm_box;
                  current_zj = current_zj   * trans_fmm_box;
                  current_gxj = current_gxj * trans_fmm_box;
                  current_gyj = current_gyj * trans_fmm_box;
                  current_gzj = current_gzj * trans_fmm_box;

                  // 鏡像点の追加処理 (addMirroredPoints)
                  // この中で sourceHost.push_back が行われる場合、その分もカウントが必要
                  size_t before_push = sourceHost.size();

                  // --- ここから追加 ---
                  double sgn_array[3] = {-1.0, -1.0, -1.0}; // 反射時の座標反転設定
                  
                  // 鏡像点の生成と追加
                  //addMirroredPoints(current_xj, current_yj, current_zj, 
                  //                  current_gxj, current_gyj, current_gzj, 
                  //                  B->SRC[3], trans_fmm_box, sgn_array, 
                  //                  value, bnd, sourceHost);
                  // --- ここまで追加 ---

                  // 計算されたxj座標, gj をGPUバッファへ格納
                  sourceHost.push_back(current_xj);
                  sourceHost.push_back(current_yj);
                  sourceHost.push_back(current_zj);
                  sourceHost.push_back(current_gxj); // B->SRC[0] 相当
                  sourceHost.push_back(current_gyj); // B->SRC[1] 相当
                  sourceHost.push_back(current_gzj); // B->SRC[2] 相当
                  sourceHost.push_back(B->SRC[3]);    // 4番目は元の値を維持(必要に応じて)

                // このステップで増えた点数を加算 (/7 は 1点あたりのデータ数)
                actual_points_in_cell += (sourceHost.size() - before_push) / 7;
              }
          }


// --- added to here ---

    }                                                           //  End loop over leafs
    // ★重要：GPUがこのセルを処理する際の「正確なソース点数」を更新
    sourceSize[CJ] = actual_points_in_cell;
  }                                                             // End loop over source map


// --- added from here ---
  
    // --- xj, gj をファイルに出力 ---
    //std::ofstream outfile_xj("xj_output.txt");
    //if (!outfile_xj.is_open()) {
    //    std::cerr << "エラー: xj_output.txt を書き込み用に開けませんでした。" << std::endl;
    //    //return 1;
    //}
    //outfile_xj << std::fixed << std::setprecision(15); // 精密な出力のためにフォーマットを設定
    ////for (size_t i = 0; i < xj_flat.size(); i += 3) {
    ////    outfile_xj << xj_flat[i] << " " << xj_flat[i+1] << " " << xj_flat[i+2] << std::endl;
    //for (size_t i = 0; i < sourceHost.size(); i += 7) {
    //    outfile_xj << sourceHost[i] << " " << sourceHost[i+1] << " " << sourceHost[i+2] << std::endl;
    //}
    //outfile_xj.close();
    //std::cout << "xj を xj_output.txt に書き込みました。" << std::endl;

    //std::ofstream outfile_gj("gj_output.txt");
    //if (!outfile_gj.is_open()) {
    //    std::cerr << "エラー: gj_output.txt を書き込み用に開けませんでした。" << std::endl;
    //    //return 1;
    //}
    //outfile_gj << std::fixed << std::setprecision(15); // 精密な出力のためにフォーマットを設定
    ////for (size_t i = 0; i < gj_flat.size(); i += 3) {
    ////    outfile_gj << gj_flat[i] << " " << gj_flat[i+1] << " " << gj_flat[i+2] << std::endl;
    //for (size_t i = 3; i < sourceHost.size(); i += 7) {
    //    outfile_gj << sourceHost[i] << " " << sourceHost[i+1] << " " << sourceHost[i+2] << std::endl;
    //}
    //outfile_gj.close();
    //std::cout << "gj を gj_output.txt に書き込みました。" << std::endl;
  
// --- added to here ---

  stopTimer("Set sourceB  ");                                   // Stop timer
}

void Evaluator::setSourceBody() {                               // Set source buffer for bodies
  startTimer("Set sourceB  ");                                  // Start timer
  for( M_iter M=sourceSize.begin(); M!=sourceSize.end(); ++M ) {// Loop over source map
    CJ = M->first;                                              //  Set source cell
    sourceBegin[CJ] = sourceHost.size() / 7;                    //  Key : iterator, Value : offset of source leafs
    for( B_iter B=CJ->LEAF; B!=CJ->LEAF+CJ->NLEAF; ++B ) {      //  Loop over leafs in source cell
      sourceHost.push_back(B->X[0]);                            //   Copy x position to GPU buffer
      sourceHost.push_back(B->X[1]);                            //   Copy y position to GPU buffer
      sourceHost.push_back(B->X[2]);                            //   Copy z position to GPU buffer
      sourceHost.push_back(B->SRC[0]);                          //   Copy 1st source value to GPU buffer
      sourceHost.push_back(B->SRC[1]);                          //   Copy 2nd source value to GPU buffer
      sourceHost.push_back(B->SRC[2]);                          //   Copy 3rd source value to GPU buffer
      sourceHost.push_back(B->SRC[3]);                          //   Copy 4th source value to GPU buffer
    }                                                           //  End loop over leafs
  }                                                             // End loop over source map
  stopTimer("Set sourceB  ");                                   // Stop timer
}

void Evaluator::setSourceCell(bool isM=true) {                  // Set source buffer for cells
  startTimer("Set sourceC  ");                                  // Start timer
  for( M_iter M=sourceSize.begin(); M!=sourceSize.end(); ++M ) {// Loop over source map
    CJ = M->first;                                              //  Set source cell
    sourceBegin[CJ] = sourceHost.size();                        //  Key : iterator, Value : offset of sources
    sourceHost.push_back(CJ->X[0]);                             //  Copy x position to GPU buffer
    sourceHost.push_back(CJ->X[1]);                             //  Copy y position to GPU buffer
    sourceHost.push_back(CJ->X[2]);                             //  Copy z position to GPU buffer
    if( isM ) {                                                 //  If source is M
      for( int i=0; i!=NCOEF; ++i ) {                           //   Loop over coefs in source cell
        sourceHost.push_back((CJ->M[i]).real());                //    Copy real multipole to GPU buffer
        sourceHost.push_back((CJ->M[i]).imag());                //    Copy imaginary multipole to GPU buffer
      }                                                         //   End loop over coefs
    } else {                                                    //  If source is L
      for( int i=0; i!=NCOEF; ++i ) {                           //   Loop over coefs in source cell
        sourceHost.push_back((CJ->L[i]).real());                //    Copy real multipole to GPU buffer
        sourceHost.push_back((CJ->L[i]).imag());                //    Copy imaginary multipole to GPU buffer
      }                                                         //   End loop over coefs
    }                                                           //  Endif for source type
  }                                                             // End loop over source map
  stopTimer("Set sourceC  ");                                   // Stop timer
}

void Evaluator::setTargetBody(Lists lists, Maps flags) {        // Set target buffer for bodies
  startTimer("Set targetB  ");                                  // Start timer
  double trans_fmm_box = global_trans_fmm_box;
  int key = 0;                                                  // Initialize key to range of coefs in source cells
  for( CI=CIB; CI!=CIE; ++CI ) {                                // Loop over target cells
    if( !lists[CI-CI0].empty() ) {                              //  If the interation list is not empty
      BI0 = CI->LEAF;                                           //   Set target bodies begin iterator
      BIN = CI->LEAF + CI->NLEAF;                               //   Set target bodies end iterator
      int blocks = (BIN - BI0 - 1) / THREADS + 1;               //   Number of thread blocks needed for this target cell
      for( int i=0; i!=blocks; ++i ) {                          //   Loop over thread blocks
        keysHost.push_back(key);                                //    Save key to range of leafs in source cells
      }                                                         //   End loop over thread blocks
      key += 3*lists[CI-CI0].size()+1;                          //   Increment key counter
      rangeHost.push_back(lists[CI-CI0].size());                //   Save size of interaction list
      for( L_iter L=lists[CI-CI0].begin(); L!=lists[CI-CI0].end(); ++L ) {//  Loop over interaction list
        CJ = *L;                                                //   Set source cell
        rangeHost.push_back(sourceBegin[CJ]);                   //    Set begin index of coefs in source cell
        rangeHost.push_back(sourceSize[CJ]);                    //    Set number of coefs in source cell
        rangeHost.push_back(flags[CI-CI0][CJ]);                 //    Set periodic image flag of source cell
      }                                                         //   End loop over interaction list
      targetBegin[CI] = targetHost.size() / 6;                  //   Key : iterator, Value : offset of target leafs
      for( B_iter B=BI0; B!=BIN; ++B ) {                        //   Loop over leafs in target cell
        //targetHost.push_back(B->X[0]);                          //    Copy x position to GPU buffer
        //targetHost.push_back(B->X[1]);                          //    Copy y position to GPU buffer
        //targetHost.push_back(B->X[2]);                          //    Copy z position to GPU buffer
        targetHost.push_back(B->X[0]*trans_fmm_box);                          //    Copy x position to GPU buffer
        targetHost.push_back(B->X[1]*trans_fmm_box);                          //    Copy y position to GPU buffer
        targetHost.push_back(B->X[2]*trans_fmm_box);                          //    Copy z position to GPU buffer
        targetHost.push_back(B->SRC[0]);                        //    Copy 1st target value to GPU buffer
        targetHost.push_back(B->SRC[1]);                        //    Copy 2nd target value to GPU buffer
        targetHost.push_back(B->SRC[2]);                        //    Copy 3rd target value to GPU buffer
      }                                                         //   End loop over leafs
      int numPad = blocks * THREADS - (BIN - BI0);              //   Number of elements to pad in target GPU buffer
      for( int i=0; i!=numPad; ++i ) {                          //   Loop over elements to pad
        targetHost.push_back(0);                                //    Pad x position in GPU buffer
        targetHost.push_back(0);                                //    Pad y position in GPU buffer
        targetHost.push_back(0);                                //    Pad z position in GPU buffer
        targetHost.push_back(0);                                //    Pad 1st target value to GPU buffer
        targetHost.push_back(0);                                //    Pad 2nd target value to GPU buffer
        targetHost.push_back(0);                                //    Pad 3rd target value to GPU buffer
      }                                                         //   End loop over elements to pad
    }                                                           //  End if for empty interation list
  }                                                             // End loop over target cells
  stopTimer("Set targetB  ");                                   // Stop timer
}

void Evaluator::setTargetCell(Lists lists, Maps flags) {        // Set target buffer for cells
  startTimer("Set targetC  ");                                  // Start timer
  int key = 0;                                                  // Initialize key to range of coefs in target cells
  for( CI=CIB; CI!=CIE; ++CI ) {                                // Loop over target cells
    if( !lists[CI-CI0].empty() ) {                              //  If the interation list is not empty
      keysHost.push_back(key);                                  //   Save key to range of coefs in target cells
      key += 3*lists[CI-CI0].size()+1;                          //   Increment key counter
      rangeHost.push_back(lists[CI-CI0].size());                //   Save size of interaction list
      for( L_iter L=lists[CI-CI0].begin(); L!=lists[CI-CI0].end(); ++L ) {//  Loop over interaction list
        CJ = *L;                                                //    Set target cell
        int begin = sourceBegin[CJ];                            //    Get begin index of coefs in source cell
        int size = sourceSize[CJ];                              //    Get number of coefs in source cell
        rangeHost.push_back(begin);                             //    Set begin index of coefs in source cell
        rangeHost.push_back(size);                              //    Set number of coefs in source cell
        rangeHost.push_back(flags[CI-CI0][CJ]);                 //    Set periodic image flag of source cell
      }                                                         //   End loop over interaction list
      targetBegin[CI] = targetHost.size();                      //   Key : iterator, Value : offset of target coefs
      targetHost.push_back(CI->X[0]);                           //   Copy x position to GPU buffer
      targetHost.push_back(CI->X[1]);                           //   Copy y position to GPU buffer
      targetHost.push_back(CI->X[2]);                           //   Copy z position to GPU buffer
      for( int i=0; i!=2*NCOEF; ++i ) {                         //   Loop over coefs in target cell
        targetHost.push_back(0);                                //    Pad GPU buffer
      }                                                         //   End loop over coefs
      int numPad = 2 * THREADS * NCOEF / NTERM - 2 * NCOEF - 3; //   Number of elements to pad in target GPU buffer
      assert(numPad >= 0);                                      //   THREADS must be large enough
      for( int i=0; i!=numPad; ++i ) {                          //   Loop over elements to pad
        targetHost.push_back(0);                                //    Pad GPU buffer
      }                                                         //   End loop over elements to pad
    }                                                           //  End if for empty interation list
  }                                                             // End loop over target cells
  stopTimer("Set targetC  ");                                   // Stop timer
}

void Evaluator::getTargetBody(Lists &lists) {                   // Get body values from target buffer
  startTimer("Get targetB  ");                                  // Start timer
  for( CI=CIB; CI!=CIE; ++CI ) {                                // Loop over target cells
    if( !lists[CI-CI0].empty() ) {                              //  If the interation list is not empty
      BI0 = CI->LEAF;                                           //   Set target bodies begin iterator
      BIN = CI->LEAF + CI->NLEAF;                               //   Set target bodies end iterator
      int begin = targetBegin[CI];                              //   Offset of target leafs
      if( kernelName == Gaussian ) {                            //   If Gaussian kernel
        for( B_iter B=BI0; B!=BIN; ++B ) {                      //    Loop over target bodies
          B->TRG[0] += targetHost[6*(begin+B-BI0)+0];           //     Copy 1st target value from GPU buffer
        }                                                       //    End loop over target bodies
      } else {                                                  //   If not Gaussian kernel
        for( B_iter B=BI0; B!=BIN; ++B ) {                      //    Loop over target bodies
          B->TRG[0] += targetHost[6*(begin+B-BI0)+0];           //     Copy 1st target value from GPU buffer
          B->TRG[1] += targetHost[6*(begin+B-BI0)+1];           //     Copy 2nd target value from GPU buffer
          B->TRG[2] += targetHost[6*(begin+B-BI0)+2];           //     Copy 3rd target value from GPU buffer
          B->TRG[3] += targetHost[6*(begin+B-BI0)+3];           //     Copy 4th target value from GPU buffer
        }                                                       //    End loop over target bodies
      }                                                         //   Endif for Gaussian kernel
      lists[CI-CI0].clear();                                    //   Clear interaction list
    }                                                           //  End if for empty interation list
  }                                                             // End loop over target cells
  stopTimer("Get targetB  ");                                   // Stop timer
}

void Evaluator::getTargetCell(Lists &lists, bool isM=true) {    // Get body values from target buffer
  startTimer("Get targetC  ");                                  // Start timer
  for( CI=CIB; CI!=CIE; ++CI ) {                                // Loop over target cells
    if( !lists[CI-CI0].empty() ) {                              //  If the interation list is not empty
      int begin = targetBegin[CI];                              //   Offset of target coefs
      if( isM ) {                                               //   If target is M
        for( int i=0; i!=NCOEF; ++i ) {                         //    Loop over coefs in target cell
          CI->M[i] += complex(targetHost[begin+2*i+0],targetHost[begin+2*i+1]); // Copy real target values from GPU buffer
        }                                                       //    End loop over coefs
      } else {                                                  //   If target is L
        for( int i=0; i!=NCOEF; ++i ) {                         //    Loop over coefs in target cell
          CI->L[i] += complex(targetHost[begin+2*i+0],targetHost[begin+2*i+1]); // Copy real target values from GPU buffer
        }                                                       //    End loop over coefs
      }                                                         //   Endif for target type
      lists[CI-CI0].clear();                                    //   Clear interaction list
    }                                                           //  End if for empty interation list
  }                                                             // End loop over target cells
  stopTimer("Get targetC  ");                                   // Stop timer
}

void Evaluator::clearBuffers() {                                // Clear GPU buffers
  startTimer("Clear buffer ");                                  // Start timer
  keysHost.clear();                                             // Clear keys vector
  rangeHost.clear();                                            // Clear range vector
  constHost.clear();                                            // Clear const vector
  sourceHost.clear();                                           // Clear source vector
  targetHost.clear();                                           // Clear target vector
  sourceBegin.clear();                                          // Clear map for offset of source cells
  sourceSize.clear();                                           // Clear map for size of source cells
  targetBegin.clear();                                          // Clear map for offset of target cells
  stopTimer("Clear buffer ");                                   // Stop timer
}

void Evaluator::testMACP2P(C_iter Ci, C_iter Cj) {              // Test multipole acceptance criteria for P2P kernel
  listP2P[Ci-CI0].push_back(Cj);                                // Push source cell into P2P interaction list
  flagP2P[Ci-CI0][Cj] |= Iperiodic;                             // Flip bit of periodic image flag
  NP2P++;                                                       // Count P2P kernel execution
}

void Evaluator::testMACM2L(C_iter Ci, C_iter Cj) {              // Test multipole acceptance criteria for M2L kernel
  vect dist = Ci->X - Cj->X - Xperiodic;                        // Distance vector between cells
  real R = std::sqrt(norm(dist));                               // Distance between cells
  if( Ci->R + Cj->R > THETA*R ) {                               // If cell is too large
    Pair pair(Ci,Cj);                                           //  Form pair of interacting cells
    pairs.push(pair);                                           //  Push interacting pair into stack
  } else {                                                      // If cell is small enough
    listM2L[Ci-CI0].push_back(Cj);                              //  Push source cell into M2L interaction list
    flagM2L[Ci-CI0][Cj] |= Iperiodic;                           //  Flip bit of periodic image flag
    NM2L++;                                                     //  Count M2L kernel execution
  }                                                             // Endif for interaction
}

void Evaluator::testMACM2P(C_iter Ci, C_iter Cj) {              // Test multipole acceptance criteria for M2P kernel
  vect dist = Ci->X - Cj->X - Xperiodic;                        // Distance vector between cells
  real R = std::sqrt(norm(dist));                               // Distance between cells
  if( Ci->NCHILD != 0 || Ci->R + Cj->R > THETA*R ) {            // If target is not twig or cell is too large
    Pair pair(Ci,Cj);                                           //  Form pair of interacting cells
    pairs.push(pair);                                           //  Push interacting pair into stack
  } else {                                                      // If target is twig and cell is small enough
    listM2P[Ci-CI0].push_back(Cj);                              //  Push source cell into M2P interaction list
    flagM2P[Ci-CI0][Cj] |= Iperiodic;                           //  Flip bit of periodic image flag
    NM2P++;                                                     //  Count M2P kernel execution
  }                                                             // Endif for interaction
}

void Evaluator::timeKernels() {                                 // Time all kernels for auto-tuning
  Bodies ibodies(NCRIT), jbodies(NCRIT);                        // Artificial bodies
  for( B_iter Bi=ibodies.begin(),Bj=jbodies.begin(); Bi!=ibodies.end(); ++Bi, ++Bj ) {// Loop over artificial bodies
    Bi->X = 0;                                                  //  Set coordinates of target body
    Bj->X = 1;                                                  //  Set coordinates of source body
  }                                                             // End loop over artificial bodies
  Cells icells, jcells;                                         // Artificial cells
  icells.resize(100);                                           // 100 artificial target cells
  jcells.resize(100);                                           // 100 artificial source cells
  CI0 = icells.begin();                                         // Set global begin iterator for source
  for( C_iter Ci=icells.begin(); Ci!=icells.end(); ++Ci ) {     // Loop over target cells
    Ci->X = 0;                                                  //  Set coordinates of target cell
    Ci->NLEAF = NCRIT;                                          //  Number of leafs in target cell
    Ci->LEAF = ibodies.begin();                                 //  Leaf iterator in target cell
  }                                                             // End loop over target cells
  for( C_iter Cj=jcells.begin(); Cj!=jcells.end(); ++Cj ) {     // Loop over source cells
    Cj->X = 1;                                                  //  Set coordinates of source cell
    Cj->NLEAF = NCRIT;                                          //  Number of leafs in source cell
    Cj->LEAF = jbodies.begin();                                 //  Leaf iterator in source cell
  }                                                             // End loop over source cells
  listM2L.resize(icells.size());                                // Resize M2L interaction list
  listM2P.resize(icells.size());                                // Resize M2P interaction list
  listP2P.resize(icells.size());                                // Resize P2P interaction list
  flagM2L.resize(icells.size());                                // Resize M2L periodic image flag
  flagM2P.resize(icells.size());                                // Resize M2P periodic image flag
  flagP2P.resize(icells.size());                                // Resize P2P periodic image flag
  for( C_iter Ci=icells.begin(); Ci!=icells.end(); ++Ci ) {     // Loop over target cells
    for( C_iter Cj=jcells.begin(); Cj!=jcells.end(); ++Cj ) {   //  Loop over source cells
      listP2P[Ci-CI0].push_back(Cj);                            //   Push source cell into P2P interaction list
      listM2P[Ci-CI0].push_back(Cj);                            //   Push source cell into P2P interaction list
      listM2L[Ci-CI0].push_back(Cj);                            //   Push source cell into P2P interaction list
    }                                                           //  End loop over source cells
  }                                                             // End loop over target cells
  startTimer("P2P kernel   ");                                  // Start timer
  evalP2P(icells);                                              // Evaluate P2P kernel
  timeP2P = stopTimer("P2P kernel   ") / NCRIT / NCRIT;         // Stop timer
  startTimer("M2L kernel   ");                                  // Start timer
  evalM2L(icells);                                              // Evaluate M2L kernel
  timeM2L = stopTimer("M2L kernel   ");                         // Stop timer
  startTimer("M2P kernel   ");                                  // Start timer
  evalM2P(icells);                                              // Evaluate M2P kernel
  timeM2P = stopTimer("M2P kernel   ") / NCRIT;                 // Stop timer
}

void Evaluator::traversePeriodic(Cells &cells, Cells &jcells, int method) {// Traverse tree for periodic cells
  int numNeighbors = 1;                                         // Number of neighbors
  for (int d=0; d<3; d++)                                       // Loop over dimensions
    numNeighbors *= IMAGEDIM[d] == 0 ? 1 : 3;                   //  Multiply by 3 for each dimension
  numNeighbors--;                                               // Subtract self
  C_iter Cj = jcells.end()-1;                                   // Initialize iterator for periodic source cell
  for( int level=0; level<IMAGES-1; ++level ) {                 // Loop over sublevels of tree
    for( int I=0; I!=numNeighbors; ++I, --Cj ) {                //  Loop over periodic images (exclude center)
      switch (method) {                                         //   Switch between method
      case 0 :                                                  //   0 : treecode
        for( C_iter Ci=cells.begin(); Ci!=cells.end(); ++Ci ) { //   Loop over cells
          if( Ci->NCHILD == 0 ) {                               //     If cell is twig
            listM2P[Ci-CI0].push_back(Cj);                      //      Push source cell into M2P interaction list
            flagM2P[Ci-CI0][Cj] = Icenter;                      //      Flip bit of periodic image flag
          }                                                     //     Endif for twig
        }                                                       //    End loop over cells
        break;                                                  //    Terminate this case
      case 1 :                                                  //   1 : FMM
      case 2 :                                                  //   2 : hybrid
        C_iter Ci = cells.end() - 1;                            //    Set root cell as target
        listM2L[Ci-CI0].push_back(Cj);                          //    Push source cell into M2L interaction list
        flagM2L[Ci-CI0][Cj] = Icenter;                          //    Flip bit of periodic image flag
        break;                                                  //    Terminate this case
      }                                                         //   End switch between methods
    }                                                           //  End loop over x periodic direction
  }                                                             // End loop over sublevels of tree
}

void Evaluator::evalP2P(Bodies &ibodies, Bodies &jbodies, bool onCPU) {// Evaluate P2P
  int numIcall = int(ibodies.size()-1)/MAXBODY+1;               // Number of icall loops
  int numJcall = int(jbodies.size()-1)/MAXBODY+1;               // Number of jcall loops
  int ioffset = 0;                                              // Initialzie offset for icall loops
  if( IMAGES == 0 ) {                                           // If free boundary condition
    Iperiodic = Icenter;                                        //  Set periodic image flag to center
  } else {                                                      // Else if periodic boundary condition
    int I = 0;                                                  //  Initialize index of periodic image
    for( int ix=-1; ix<=1; ++ix ) {                             //  Loop over x periodic direction
      for( int iy=-1; iy<=1; ++iy ) {                           //   Loop over y periodic direction
        for( int iz=-1; iz<=1; ++iz, ++I ) {                    //    Loop over z periodic direction
          if( !ix|IMAGEDIM[0] && !iy|IMAGEDIM[1] && !iz|IMAGEDIM[2] ) { // If match periodic dimension
            Iperiodic |= 1 << I;                                //      Set periodic image flag
          }                                                     //     Endif for periodic dimension
        }                                                       //    End loop over z periodic direction
      }                                                         //   End loop over y periodic direction
    }                                                           //  End loop over x periodic direction
  }                                                             // Endif for periodic boundary condition

// --- added from here ---

    int njm = global_njm;   // 鏡像を含めた計算領域の数
    //int npl = 8;   // ガウス・ルジャンドル求積点の数 (Fortranの npl)
    int npl = global_npl;   // ガウス・ルジャンドル求積点の数 (Fortranの npl)
    //std::cout << "npl " << npl << std::endl;
    int nir = ibodies.size();  // セグメントの数 (Fortranの nir)
    //std::cout << "Direct nir " << nir << std::endl;
    int np = nir;  // 現時点では、総点数 (np) が総セグメント数 (nir) と等しいと仮定します。

    // 周期境界条件の初期化 (例: x方向は周期的、y,z方向は固体壁)
    //bnd[0] = true;  // x方向
    //bnd[1] = false;  // y方向
    //bnd[2] = false; // z方向
    // これを簡単に書くと下記。IMAGEDIM[i] == 1 なら true, 1でなければ false という内容。
    for (int i = 0; i < 3; ++i) {
        bnd[i] = (IMAGEDIM[i] == 1);
    }

    // value 構造体の初期化
    Value value;
    //value.Box1 = {0.00628, 0.0005, 0.0005};   // 例: 箱の半分の寸法
    //value.Box2 = {0.01256, 0.001, 0.001}; // 例: 箱の全体の寸法
    value.Box1 = {global_value.Box1[0], global_value.Box1[1], global_value.Box1[2]};   // 例: 箱の半分の寸法
    value.Box2 = {global_value.Box2[0], global_value.Box2[1], global_value.Box2[2]}; // 例: 箱の全体の寸法
    double trans_fmm_box = global_trans_fmm_box;

    // ss, cn は evaluator.h でグローバル変数として読み込まれている
    // ss (ソース点, Fortranの ss(3,npmax) に対応)
    // C++では ss[点インデックス][座標インデックス]
    // cn (接続性, Fortranの cn(2,npmax) に対応)
    // C++では cn[点インデックス][タイプインデックス]

    //std::ofstream outfile_ss("ss_input_d.txt");
    //if (!outfile_ss.is_open()) {
    //    std::cerr << "エラー: ss_input_d.txt を開けませんでした。" << std::endl;
    //} else {
    //    outfile_ss << std::fixed << std::setprecision(15); 
    //    for (size_t i = 0; i < ss.size(); ++i) { 
    //       // outfile_ss << ss[i][0] << " " << ss[i][1] << " " << ss[i][2] << std::endl;
    //        outfile_ss << ss[i][0] << " " << ss[i][1] << " " << ss[i][2] << " " << cn[i][0] << " " << cn[i][1] << std::endl;
    //    }
    //    outfile_ss.close();
    //    std::cout << "ss を ss_input_d.txt に書き込みました。" << std::endl;
    //}


    // --- xx2, ww2 の取得 ---
    // ガウス積分のノード(xx2)と重み(ww2)の定義 (npl=8)
    //const double xx2[8] = {
    //    -0.96028985647228249, -0.79666647739676466, -0.52553240990292349, -0.18343464251973923,
    //     0.18343464251973923,  0.52553240990292349,  0.79666647739676466,  0.96028985647228249
    //};
    //const double ww2[8] = {
    //    0.10122853635344867, 0.22238103446972909, 0.31370664588399411, 0.36268378337504503,
    //    0.36268378337504503, 0.31370664588399411, 0.22238103446972909, 0.10122853635344867
    //};
    const std::vector<double>& xx2 = global_xx2;
    const std::vector<double>& ww2 = global_ww2;
    //std::cout << "xx2[0] " << xx2[0] << std::endl;

    int k_skipped_segments = 0; // Fortranの k に対応 (スキップされたセグメントの数)

// --- added to here ---

  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall
    BI0 = ibodies.begin()+ioffset;                              //  Set target bodies begin iterator
    BIN = ibodies.begin()+std::min(ioffset+MAXBODY,int(ibodies.size()));// Set target bodies end iterator
    int joffset = 0;                                            //  Initialize offset for jcall loops
    for( int jcall=0; jcall!=numJcall; ++jcall ) {              //  Loop over jcall
      BJ0 = jbodies.begin()+joffset;                            //  Set source bodies begin iterator
      BJN = jbodies.begin()+std::min(joffset+MAXBODY,int(jbodies.size()));// Set source bodies end iterator
      if( onCPU ) {                                             //  If calculation is to be done on CPU
        Xperiodic = 0;                                          //   Set periodic coordinate offset
	vect Xp = Xperiodic;                                    //   Define coordinate offset vector
        selectP2P_CPU(Xp);                                      //   Select P2P_CPU kernel
      } else {                                                  //  If calculation is to be done on GPU
        constHost.push_back(2*R0);                              //   Copy domain size to GPU buffer constDevc[0]
        constHost.push_back(IMAGES);                            //   Copy number of images to GPU buffer constDevc[1]
       // GPU計算の準備
        sourceHost.clear(); // ★ブロックごとにバッファをクリア（重要）
        int current_source_count = 0; // カウンタを用意

        for( B_iter B=BJ0; B!=BJN; ++B ) {                      //   Loop over source bodies

// --- added from here ---
          // 各ソースボディ(セグメント)のインデックス取得 (0-based)
          //int j_idx = std::distance(jbodies.begin(), B);

          // ★修正1: std::distance ではなく IBODY を使う
          int idx = B->IBODY;  
        
          std::vector<double> sjm(3), sj(3), sjp(3);
          // 隣接点取得 (j_idx+1 で Fortran 1-based に合わせる)
          // 注: ss, value, cn, bnd は Evaluator のメンバ変数またはグローバルと想定
          //adjacentPoints(ss, j_idx + 1, sjm, sj, sjp, value, cn);
          adjacentPoints(ss, idx + 1, sjm, sj, sjp, value, cn);

          // if(cn(2,j)<0) then
          // Fortranの cn(2,j) は C++の cn[j_idx][1] に対応します。
          //if (cn[j_idx][1] < 0) {
          if (cn[idx][1] < 0) {
              k_skipped_segments++; // セグメントをスキップ
          } else {
              // do i=1,npl
              for (int i = 0; i < npl; ++i) {

                  // xa, ya, za はセグメントの半分長さを表します。
                  double xa = 0.5 * (sjp[0] - sj[0]);
                  double ya = 0.5 * (sjp[1] - sj[1]);
                  double za = 0.5 * (sjp[2] - sj[2]);

                  // 標準区間 [-1, 1] の求積点 xx2[i] を物理座標に線形マッピング
                  double xx1 = xa * (xx2[i] + 1.0) + sj[0];
                  double yy1 = ya * (xx2[i] + 1.0) + sj[1];
                  double zz1 = za * (xx2[i] + 1.0) + sj[2];

                  // 周期境界条件を使用してxj点を変換
                  double current_xj, current_yj, current_zj;
                  double current_gxj, current_gyj, current_gzj;

                  if (bnd[0]) { // x-次元
                      if (std::abs(xx1) > value.Box1[0]) {
                          current_xj = xx1 - std::copysign(value.Box2[0], xx1);
                      } else {
                          current_xj = xx1;
                      }
                  } else {
                      current_xj = xx1;
                  }

                  if (bnd[1]) { // y-次元
                      if (std::abs(yy1) > value.Box1[1]) {
                          current_yj = yy1 - std::copysign(value.Box2[1], yy1);
                      } else {
                          current_yj = yy1;
                      }
                  } else {
                      current_yj = yy1;
                  }

                  if (bnd[2]) { // z-次元
                      if (std::abs(zz1) > value.Box1[2]) {
                          current_zj = zz1 - std::copysign(value.Box2[2], zz1);
                      } else {
                          current_zj = zz1;
                      }
                  } else {
                      current_zj = zz1;
                  }

                  current_gxj = -ww2[i] * xa;
                  current_gyj = -ww2[i] * ya;
                  current_gzj = -ww2[i] * za;

                  current_xj = current_xj   * trans_fmm_box;
                  current_yj = current_yj   * trans_fmm_box;
                  current_zj = current_zj   * trans_fmm_box;
                  current_gxj = current_gxj * trans_fmm_box;
                  current_gyj = current_gyj * trans_fmm_box;
                  current_gzj = current_gzj * trans_fmm_box;

                  // 鏡像点の生成と追加
                  double sgn_array[3] = {-1.0, -1.0, -1.0}; // 反射時の座標反転設定

                  int before_mirror = sourceHost.size() / 7;

                  addMirroredPoints(current_xj, current_yj, current_zj, 
                                    current_gxj, current_gyj, current_gzj, 
                                    B->SRC[3], trans_fmm_box, sgn_array, 
                                    value, bnd, sourceHost);

                  int after_mirror = sourceHost.size() / 7;
                  current_source_count += (after_mirror - before_mirror);

                  // 計算されたxj座標, gj をGPUバッファへ格納
                  sourceHost.push_back(current_xj);
                  sourceHost.push_back(current_yj);
                  sourceHost.push_back(current_zj);
                  sourceHost.push_back(current_gxj); // B->SRC[0] 相当
                  sourceHost.push_back(current_gyj); // B->SRC[1] 相当
                  sourceHost.push_back(current_gzj); // B->SRC[2] 相当
                  sourceHost.push_back(B->SRC[3]);    // 4番目は元の値を維持(必要に応じて)

                current_source_count++;
              }
          }

// --- added to here ---

        }                                                       //   End loop over source bodies


// --- added from here ---
  
    // --- xj, gj をファイルに出力 ---
    //std::ofstream outfile_xj("xj_output_d.txt");
    //if (!outfile_xj.is_open()) {
    //    std::cerr << "エラー: xj_output_d.txt を書き込み用に開けませんでした。" << std::endl;
    //    //return 1;
    //}
    //outfile_xj << std::fixed << std::setprecision(15); // 精密な出力のためにフォーマットを設定
    ////for (size_t i = 0; i < xj_flat.size(); i += 3) {
    ////    outfile_xj << xj_flat[i] << " " << xj_flat[i+1] << " " << xj_flat[i+2] << std::endl;
    //for (size_t i = 0; i < sourceHost.size(); i += 7) {
    //    outfile_xj << sourceHost[i] << " " << sourceHost[i+1] << " " << sourceHost[i+2] << std::endl;
    //}
    //outfile_xj.close();
    //std::cout << "xj を xj_output_d.txt に書き込みました。" << std::endl;

    //std::ofstream outfile_gj("gj_output_d.txt");
    //if (!outfile_gj.is_open()) {
    //    std::cerr << "エラー: gj_output_d.txt を書き込み用に開けませんでした。" << std::endl;
    //    //return 1;
    //}
    //outfile_gj << std::fixed << std::setprecision(15); // 精密な出力のためにフォーマットを設定
    ////for (size_t i = 0; i < gj_flat.size(); i += 3) {
    ////    outfile_gj << gj_flat[i] << " " << gj_flat[i+1] << " " << gj_flat[i+2] << std::endl;
    //for (size_t i = 3; i < sourceHost.size(); i += 7) {
    //    outfile_gj << sourceHost[i] << " " << sourceHost[i+1] << " " << sourceHost[i+2] << std::endl;
    //}
    //outfile_gj.close();
    //std::cout << "gj を gj_output_d.txt に書き込みました。" << std::endl;
  
// --- added to here ---


        int key = 0;                                            //   Initialize key to range of leafs in source cells
        int blocks = (BIN - BI0 - 1) / THREADS + 1;             //   Number of thread blocks needed for this target cell
        for( int i=0; i!=blocks; ++i ) {                        //   Loop over thread blocks
          keysHost.push_back(key);                              //    Save key to range of leafs in source cells
        }                                                       //   End loop over thread blocks
        rangeHost.push_back(1);                                 //   Save size of interaction list
        rangeHost.push_back(0);                                 //   Set begin index of leafs
        // ソースの点数を 8倍に変更 (スキップがある場合は正確なカウントが必要)
        //rangeHost.push_back(BJN-BJ0);                           //   Set number of leafs
        //rangeHost.push_back((BJN - BJ0) * npl); 
        //rangeHost.push_back((BJN - BJ0) * npl*njm); 
        rangeHost.push_back(current_source_count); // ★正確な点数を渡す
        rangeHost.push_back(Iperiodic);                         //   Set periodic image flag
        for( B_iter B=BI0; B!=BIN; ++B ) {                      //   Loop over target bodies
          //targetHost.push_back(B->X[0]);                        //    Copy x position to GPU buffer
          //targetHost.push_back(B->X[1]);                        //    Copy y position to GPU buffer
          //targetHost.push_back(B->X[2]);                        //    Copy z position to GPU buffer
          targetHost.push_back(B->X[0]*trans_fmm_box);                        //    Copy x position to GPU buffer
          targetHost.push_back(B->X[1]*trans_fmm_box);                        //    Copy y position to GPU buffer
          targetHost.push_back(B->X[2]*trans_fmm_box);                        //    Copy z position to GPU buffer
          targetHost.push_back(B->SRC[0]);                      //    Copy 1st target value to GPU buffer
          targetHost.push_back(B->SRC[1]);                      //    Copy 2nd target value to GPU buffer
          targetHost.push_back(B->SRC[2]);                      //    Copy 3rd target value to GPU buffer
        }                                                       //   End loop over target bodies
        int numPad = blocks * THREADS - (BIN - BI0);            //   Number of elements to pad in target GPU buffer
        for( int i=0; i!=numPad; ++i ) {                        //   Loop over elements to pad
          targetHost.push_back(0);                              //    Pad x position in GPU buffer
          targetHost.push_back(0);                              //    Pad y position in GPU buffer
          targetHost.push_back(0);                              //    Pad z position in GPU buffer
          targetHost.push_back(0);                              //    Pad 1st target value to GPU buffer
          targetHost.push_back(0);                              //    Pad 2nd target value to GPU buffer
          targetHost.push_back(0);                              //    Pad 3rd target value to GPU buffer
        }                                                       //   End loop over elements to pad
        selectP2P();                                            //   Select P2P kernel
        if( kernelName == Gaussian ) {                          //   If Gaussian kernel
          for( B_iter B=BI0; B!=BIN; ++B ) {                    //    Loop over target bodies
            B->TRG[0] += targetHost[6*(B-BI0)+0];               //     Copy 1st target value from GPU buffer
          }                                                     //    End loop over target bodies
        } else {                                                //   If not Gaussian kernel
          for( B_iter B=BI0; B!=BIN; ++B ) {                    //    Loop over target bodies
            B->TRG[0] += targetHost[6*(B-BI0)+0];               //     Copy 1st target value from GPU buffer
            B->TRG[1] += targetHost[6*(B-BI0)+1];               //     Copy 2nd target value from GPU buffer
            B->TRG[2] += targetHost[6*(B-BI0)+2];               //     Copy 3rd target value from GPU buffer
            B->TRG[3] += targetHost[6*(B-BI0)+3];               //     Copy 4th target value from GPU buffer
          }                                                     //    End loop over target bodies
        }                                                       //   Endif for Gaussian kernel
        keysHost.clear();                                       //   Clear keys vector
        rangeHost.clear();                                      //   Clear range vector
        constHost.clear();                                      //   Clear const vector
        targetHost.clear();                                     //   Clear target vector
        sourceHost.clear();                                     //   Clear source vector
      }                                                         //  Endif for CPU/GPU switch
      joffset += MAXBODY;                                       //  Increment jcall offset
    }                                                           // End loop over jcall
    ioffset += MAXBODY;                                         // Increment icall offset
  }                                                             // End loop over icall
}

/*
void Evaluator::evalP2P(Bodies &ibodies, Bodies &jbodies, bool onCPU) {// Evaluate P2P
  int numIcall = int(ibodies.size()-1)/MAXBODY+1;               // Number of icall loops
  int numJcall = int(jbodies.size()-1)/MAXBODY+1;               // Number of jcall loops
  int ioffset = 0;                                              // Initialzie offset for icall loops
  if( IMAGES == 0 ) {                                           // If free boundary condition
    Iperiodic = Icenter;                                        //  Set periodic image flag to center
  } else {                                                      // Else if periodic boundary condition
    int I = 0;                                                  //  Initialize index of periodic image
    for( int ix=-1; ix<=1; ++ix ) {                             //  Loop over x periodic direction
      for( int iy=-1; iy<=1; ++iy ) {                           //   Loop over y periodic direction
        for( int iz=-1; iz<=1; ++iz, ++I ) {                    //    Loop over z periodic direction
          if( !ix|IMAGEDIM[0] && !iy|IMAGEDIM[1] && !iz|IMAGEDIM[2] ) { // If match periodic dimension
            Iperiodic |= 1 << I;                                //      Set periodic image flag
          }                                                     //     Endif for periodic dimension
        }                                                       //    End loop over z periodic direction
      }                                                         //   End loop over y periodic direction
    }                                                           //  End loop over x periodic direction
  }                                                             // Endif for periodic boundary condition
  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall
    BI0 = ibodies.begin()+ioffset;                              //  Set target bodies begin iterator
    BIN = ibodies.begin()+std::min(ioffset+MAXBODY,int(ibodies.size()));// Set target bodies end iterator
    int joffset = 0;                                            //  Initialize offset for jcall loops
    for( int jcall=0; jcall!=numJcall; ++jcall ) {              //  Loop over jcall
      BJ0 = jbodies.begin()+joffset;                            //  Set source bodies begin iterator
      BJN = jbodies.begin()+std::min(joffset+MAXBODY,int(jbodies.size()));// Set source bodies end iterator
      if( onCPU ) {                                             //  If calculation is to be done on CPU
        Xperiodic = 0;                                          //   Set periodic coordinate offset
	vect Xp = Xperiodic;                                    //   Define coordinate offset vector
        selectP2P_CPU(Xp);                                      //   Select P2P_CPU kernel
      } else {                                                  //  If calculation is to be done on GPU
        constHost.push_back(2*R0);                              //   Copy domain size to GPU buffer
        constHost.push_back(IMAGES);                            //   Copy number of images to GPU buffer
        for( B_iter B=BJ0; B!=BJN; ++B ) {                      //   Loop over source bodies
          sourceHost.push_back(B->X[0]);                        //   Copy x position to GPU buffer
          sourceHost.push_back(B->X[1]);                        //   Copy y position to GPU buffer
          sourceHost.push_back(B->X[2]);                        //   Copy z position to GPU buffer
          sourceHost.push_back(B->SRC[0]);                      //   Copy 1st source value to GPU buffer
          sourceHost.push_back(B->SRC[1]);                      //   Copy 2nd source value to GPU buffer
          sourceHost.push_back(B->SRC[2]);                      //   Copy 3rd source value to GPU buffer
          sourceHost.push_back(B->SRC[3]);                      //   Copy 4th source value to GPU buffer
        }                                                       //   End loop over source bodies
        int key = 0;                                            //   Initialize key to range of leafs in source cells
        int blocks = (BIN - BI0 - 1) / THREADS + 1;             //   Number of thread blocks needed for this target cell
        for( int i=0; i!=blocks; ++i ) {                        //   Loop over thread blocks
          keysHost.push_back(key);                              //    Save key to range of leafs in source cells
        }                                                       //   End loop over thread blocks
        rangeHost.push_back(1);                                 //   Save size of interaction list
        rangeHost.push_back(0);                                 //   Set begin index of leafs
        rangeHost.push_back(BJN-BJ0);                           //   Set number of leafs
        rangeHost.push_back(Iperiodic);                         //   Set periodic image flag
        for( B_iter B=BI0; B!=BIN; ++B ) {                      //   Loop over target bodies
          targetHost.push_back(B->X[0]);                        //    Copy x position to GPU buffer
          targetHost.push_back(B->X[1]);                        //    Copy y position to GPU buffer
          targetHost.push_back(B->X[2]);                        //    Copy z position to GPU buffer
          targetHost.push_back(B->SRC[0]);                      //    Copy 1st target value to GPU buffer
          targetHost.push_back(B->SRC[1]);                      //    Copy 2nd target value to GPU buffer
          targetHost.push_back(B->SRC[2]);                      //    Copy 3rd target value to GPU buffer
        }                                                       //   End loop over target bodies
        int numPad = blocks * THREADS - (BIN - BI0);            //   Number of elements to pad in target GPU buffer
        for( int i=0; i!=numPad; ++i ) {                        //   Loop over elements to pad
          targetHost.push_back(0);                              //    Pad x position in GPU buffer
          targetHost.push_back(0);                              //    Pad y position in GPU buffer
          targetHost.push_back(0);                              //    Pad z position in GPU buffer
          targetHost.push_back(0);                              //    Pad 1st target value to GPU buffer
          targetHost.push_back(0);                              //    Pad 2nd target value to GPU buffer
          targetHost.push_back(0);                              //    Pad 3rd target value to GPU buffer
        }                                                       //   End loop over elements to pad
        selectP2P();                                            //   Select P2P kernel
        if( kernelName == Gaussian ) {                          //   If Gaussian kernel
          for( B_iter B=BI0; B!=BIN; ++B ) {                    //    Loop over target bodies
            B->TRG[0] += targetHost[6*(B-BI0)+0];               //     Copy 1st target value from GPU buffer
          }                                                     //    End loop over target bodies
        } else {                                                //   If not Gaussian kernel
          for( B_iter B=BI0; B!=BIN; ++B ) {                    //    Loop over target bodies
            B->TRG[0] += targetHost[6*(B-BI0)+0];               //     Copy 1st target value from GPU buffer
            B->TRG[1] += targetHost[6*(B-BI0)+1];               //     Copy 2nd target value from GPU buffer
            B->TRG[2] += targetHost[6*(B-BI0)+2];               //     Copy 3rd target value from GPU buffer
            B->TRG[3] += targetHost[6*(B-BI0)+3];               //     Copy 4th target value from GPU buffer
          }                                                     //    End loop over target bodies
        }                                                       //   Endif for Gaussian kernel
        keysHost.clear();                                       //   Clear keys vector
        rangeHost.clear();                                      //   Clear range vector
        constHost.clear();                                      //   Clear const vector
        targetHost.clear();                                     //   Clear target vector
        sourceHost.clear();                                     //   Clear source vector
      }                                                         //  Endif for CPU/GPU switch
      joffset += MAXBODY;                                       //  Increment jcall offset
    }                                                           // End loop over jcall
    ioffset += MAXBODY;                                         // Increment icall offset
  }                                                             // End loop over icall
}
*/

void Evaluator::evalP2M(Cells &cells) {                         // Evaluate P2M
  CI0 = cells.begin();                                          // Set begin iterator for target
  const int numCell = MAXCELL/NCRIT/7;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int ioffset = 0;                                              // Initialzie offset for icall loops
  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall

   // ★ ここでマップをクリアするのが最適です
    sourceSize.clear();  // recommended by Gemini
    sourceBegin.clear(); // recommended by Gemini

    CIB = cells.begin()+ioffset;                                //  Set begin iterator for target per call
    CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
    constHost.push_back(2*R0);                                  //  Copy domain size to GPU buffer
    startTimer("Get list     ");                                //  Start timer
    Lists listP2M(cells.size());                                //  Define P2M interation list vector
    Maps  flagP2M(cells.size());                                //  Define P2M periodic image flag
    for( CI=CIB; CI!=CIE; ++CI ) {                              //  Loop over target cells
      CI->M = CI->L = 0;                                        //   Initialize multipole & local coefficients
      if( CI->NCHILD == 0 ) {                                   //   If cell is a twig
        listP2M[CI-CI0].push_back(CI);                          //    Push source cell into P2M interaction list
        flagP2M[CI-CI0][CI] |= Icenter;                         //    Flip bit of periodic image flag
        //sourceSize[CI] = CI->NLEAF;                             //    Key : iterator, Value : number of leafs
        //sourceSize[CI] = CI->NLEAF*global_npl;                             //    Key : iterator, Value : number of leafs
        //sourceSize[CI] = CI->NLEAF*global_npl*global_njm;                             //    Key : iterator, Value : number of leafs
        // ここで一旦 CI を sourceSize に登録（キーを作成）。
        // 値は何でも良い（後の setSourceBody8pMirror で正確な値に更新されるため）
        sourceSize[CI] = 0;
      }                                                         //   End loop over cells topdown
    }                                                           //  End loop over source map
    stopTimer("Get list     ");                                 //  Stop timer
    //setSourceBody();                                            //  Set source buffer for bodies
    //setSourceBody8p();                                            //  Set source buffer for bodies
    setSourceBody8pMirror();                                            //  Set source buffer for bodies
    setTargetCell(listP2M,flagP2M);                             //  Set target buffer for cells
    selectP2M();                                                //  Select P2M kernel
    getTargetCell(listP2M);                                     //  Get body values from target buffer
    clearBuffers();                                             //  Clear GPU buffers
    ioffset += numCell;                                         //  Increment ioffset
  }                                                             // End loop over icall
}

void Evaluator::evalM2M(Cells &cells) {                         // Evaluate M2M
  CI0 = cells.begin();                                          // Set begin iterator for target
  const int numCell = MAXCELL/NCOEF/2;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int level = getLevel(CI0->ICELL);                             // Level of twig
  while( level != -1 ) {                                        // While level of target is not past root level
    int ioffset = 0;                                            //  Initialzie offset for icall loops
    for( int icall=0; icall!=numIcall; ++icall ) {              //  Loop over icall
      CIB = cells.begin()+ioffset;                              //   Set begin iterator for target per call
      CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
      constHost.push_back(2*R0);                                //   Copy domain size to GPU buffer
      startTimer("Get list     ");                              //   Start timer
      Lists listM2M(cells.size());                              //   Define M2M interation list vector
      Maps  flagM2M(cells.size());                              //   Define M2M periodic image flag
      for( CI=CIB; CI!=CIE; ++CI ) {                            //   Loop over cells bottomup (except root cell)
        if( getLevel(CI->ICELL) == level ) {                    //    If target cell is at current level
          for( int i=0; i<CI->NCHILD; ++i ) {                   //     Loop over child cells
            CJ = CI0 + CI->CHILD[i];                            //      Set iterator for source cell
            listM2M[CI-CI0].push_back(CJ);                      //      Push source cell into M2M interaction list
            flagM2M[CI-CI0][CJ] |= Icenter;                     //      Flip bit of periodic image flag
            sourceSize[CJ] = 2 * NCOEF;                         //      Key : iterator, Value : number of coefs
          }                                                     //     End loop over child cells
        }                                                       //    Endif for current level
      }                                                         //   End loop over cells
      stopTimer("Get list     ");                               //   Stop timer
      setSourceCell();                                          //   Set source buffer for cells
      setTargetCell(listM2M,flagM2M);                           //   Set target buffer for cells
      selectM2M();                                              //   Select M2M kernel
      getTargetCell(listM2M);                                   //   Get body values from target buffer
      clearBuffers();                                           //   Clear GPU buffers
      ioffset += numCell;                                       //   Increment ioffset
    }                                                           //  End loop over icall
    level--;                                                    //  Decrement level
  }                                                             // End while loop over levels
}

void Evaluator::evalM2L(Cells &cells, bool kernel) {            // Evaluate M2L
  CI0 = cells.begin();                                          // Set begin iterator
  const int numCell = MAXCELL/NCOEF/2;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int ioffset = 0 * kernel;                                     // Initialzie offset for icall loops
  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall
    CIB = cells.begin()+ioffset;                                //  Set begin iterator for target per call
    CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
    constHost.push_back(2*R0);                                  //  Copy domain size to GPU buffer
    startTimer("Get list     ");                                //  Start timer
    for( CI=CIB; CI!=CIE; ++CI ) {                              //  Loop over target cells
      for( L_iter L=listM2L[CI-CI0].begin(); L!=listM2L[CI-CI0].end(); ++L ) {//  Loop over interaction list
        CJ = *L;                                                //    Set source cell
        sourceSize[CJ] = 2 * NCOEF;                             //    Key : iterator, Value : number of coefs
      }                                                         //   End loop over interaction list
    }                                                           //  End loop over target cells
    stopTimer("Get list     ");                                 //  Stop timer
    setSourceCell();                                            //  Set source buffer for cells
    setTargetCell(listM2L,flagM2L);                             //  Set target buffer for cells
    selectM2L();                                                //  Select M2L kernel
    getTargetCell(listM2L,false);                               //  Get body values from target buffer
    clearBuffers();                                             //  Clear GPU buffers
    ioffset += numCell;                                         //  Increment ioffset
  }                                                             // End loop over icall
  listM2L.clear();                                              // Clear interaction lists
  flagM2L.clear();                                              // Clear periodic image flags
}

void Evaluator::evalM2P(Cells &cells, bool kernel) {            // Evaluate M2P
  CI0 = cells.begin();                                          // Set begin iterator for target
  const int numCell = MAXCELL/NCRIT/7;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int ioffset = 0 * kernel;                                     // Initialzie offset for icall loops
  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall
    CIB = cells.begin()+ioffset;                                //  Set begin iterator for target per call
    CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
    constHost.push_back(2*R0);                                  //  Copy domain size to GPU buffer
    startTimer("Get list     ");                                //  Start timer
    for( CI=CIB; CI!=CIE; ++CI ) {                              //  Loop over target cells
      for( L_iter L=listM2P[CI-CI0].begin(); L!=listM2P[CI-CI0].end(); ++L ) {//  Loop over interaction list
        CJ = *L;                                                //    Set source cell
        sourceSize[CJ] = 2 * NCOEF;                             //    Key : iterator, Value : number of coefs
      }                                                         //   End loop over interaction list
    }                                                           //  End loop over target cells
    stopTimer("Get list     ");                                 //  Stop timer
    setSourceCell();                                            //  Set source buffer for cells
    setTargetBody(listM2P,flagM2P);                             //  Set target buffer for bodies
    selectM2P();                                                //  Select M2P kernel
    getTargetBody(listM2P);                                     //  Get body values from target buffer
    clearBuffers();                                             //  Clear GPU buffers
    ioffset += numCell;                                         //  Increment ioffset
  }                                                             // End loop over icall
  listM2P.clear();                                              // Clear interaction lists
  flagM2P.clear();                                              // Clear periodic image flags
}

void Evaluator::evalP2P(Cells &cells, bool kernel) {            // Evaluate P2P
  CI0 = cells.begin();                                          // Set begin iterator
  const int numCell = MAXCELL/NCRIT/7;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int ioffset = 0 * kernel;                                     // Initialzie offset for icall loops
  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall

   // ★ ここでマップをクリアするのが最適です
    sourceSize.clear();  // recommended by Gemini
    sourceBegin.clear(); // recommended by Gemini

    CIB = cells.begin()+ioffset;                                //  Set begin iterator for target per call
    CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
    constHost.push_back(2*R0);                                  //  Copy domain size to GPU buffer constDevc[0]
    constHost.push_back(1);                                     //  Number of images should be 1 for cell P2P constDevc[1]

    // ★ ここから追加：FMM座標系における壁の座標 ★
    // 例：元の物理領域が 0 < y < 2Ly で、FMMの箱の中心にシフトされているなら
    // Ymin = -Ly * trans_fmm_box; のような値になります。
    double Ymin_value = - global_value.Box1[1] * global_trans_fmm_box;
    double Ymax_value =   global_value.Box1[1] * global_trans_fmm_box;
    double Zmin_value = - global_value.Box1[2] * global_trans_fmm_box;
    double Zmax_value =   global_value.Box1[2] * global_trans_fmm_box;
    //constHost.push_back( Ymin_value ); // constDevc[2]
    //constHost.push_back( Ymax_value ); // constDevc[3]
    //constHost.push_back( Zmin_value ); // constDevc[4]
    //constHost.push_back( Zmax_value ); // constDevc[5]

    // ★新設した関数で、GPUへ壁の座標を強制転送！★
    set_wall_constants_GPU(Ymin_value, Ymax_value, Zmin_value, Zmax_value);
    // ★ ここまで追加 ★

    startTimer("Get list     ");                                //  Start timer
    for( CI=CIB; CI!=CIE; ++CI ) {                              //  Loop over target cells
      for( L_iter L=listP2P[CI-CI0].begin(); L!=listP2P[CI-CI0].end(); ++L ) {//  Loop over interaction list
        CJ = *L;                                                //    Set source cell
        //sourceSize[CJ] = CJ->NLEAF;                             //    Key : iterator, Value : number of leafs
        //sourceSize[CJ] = CJ->NLEAF*global_npl;                             //    Key : iterator, Value : number of leafs
        //sourceSize[CJ] = CJ->NLEAF*global_npl*global_njm;                             //    Key : iterator, Value : number of leafs
        // ここで一旦 CI を sourceSize に登録（キーを作成）。
        // 値は何でも良い（後の setSourceBody8pMirror で正確な値に更新されるため）
        sourceSize[CJ] = 0;
      }                                                         //   End loop over interaction list
    }                                                           //  End loop over target cells
    stopTimer("Get list     ");                                 //  Stop timer
    //setSourceBody();                                            //  Set source buffer for bodies
    //setSourceBody8p();                                            //  Set source buffer for bodies
    setSourceBody8pMirror();                                            //  Set source buffer for bodies
    setTargetBody(listP2P,flagP2P);                             //  Set target buffer for bodies
    //selectP2P();                                                //  Select P2P kernel
    selectP2P_FMM();                                                //  Select P2P kernel
    getTargetBody(listP2P);                                     //  Get body values from target buffer
    clearBuffers();                                             //  Clear GPU buffers
    ioffset += numCell;                                         //  Increment ioffset
  }                                                             // End loop over icall
  listP2P.clear();                                              // Clear interaction lists
  flagP2P.clear();                                              // Clear periodic image flags
}

void Evaluator::evalL2L(Cells &cells) {                         // Evaluate L2L
  CI0 = cells.begin();                                          // Set begin iterator
  const int numCell = MAXCELL/NCOEF/2;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int maxLevel = getLevel(CI0->ICELL);                          // Level of twig
  int level = 1;                                                // Start level from 1
  while( level != maxLevel+1 ) {                                // While level of source is not root level
    int ioffset = 0;                                            //  Initialzie offset for icall loops
    for( int icall=0; icall!=numIcall; ++icall ) {              //  Loop over icall
      CIB = cells.begin()+ioffset;                              //   Set begin iterator for target per call
      CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
      constHost.push_back(2*R0);                                //   Copy domain size to GPU buffer
      startTimer("Get list     ");                              //   Start timer
      Lists listL2L(cells.size());                              //   Define L2L interation list vector
      Maps  flagL2L(cells.size());                              //   Define L2L periodic image flag
      for( CI=CIE-2; CI!=CIB-1; --CI ) {                        //   Loop over cells topdown (except root cell)
        if( getLevel(CI->ICELL) == level ) {                    //    If target cell is at current level
          CJ = CI0 + CI->PARENT;                                //     Set source cell iterator
          listL2L[CI-CI0].push_back(CJ);                        //     Push source cell into L2L interaction list
          flagL2L[CI-CI0][CJ] |= Icenter;                       //     Flip bit of periodic image flag
          if( sourceSize[CJ] == 0 ) {                           //     If the source cell has not been stored yet
            sourceSize[CJ] = 2 * NCOEF;                         //      Key : iterator, Value : number of coefs
          }                                                     //     Endif for current level
        }                                                       //    Endif for stored source cell
      }                                                         //   End loop over cells topdown
      stopTimer("Get list     ");                               //   Stop timer
      setSourceCell(false);                                     //   Set source buffer for cells
      setTargetCell(listL2L,flagL2L);                           //   Set target buffer for cells
      selectL2L();                                              //   Select L2L kernel
      getTargetCell(listL2L,false);                             //   Get body values from target buffer
      clearBuffers();                                           //   Clear GPU buffers
      ioffset += numCell;                                       //   Increment ioffset
    }                                                           //  End loop over icall
    level++;                                                    //  Increment level
  }                                                             // End while loop over levels
}

void Evaluator::evalL2P(Cells &cells) {                         // Evaluate L2P
  CI0 = cells.begin();                                          // Set begin iterator
  const int numCell = MAXCELL/NCRIT/7;                          // Number of cells per icall
  int numIcall = int(cells.size()-1)/numCell+1;                 // Number of icall loops
  int ioffset = 0;                                              // Initialzie offset for icall loops
  for( int icall=0; icall!=numIcall; ++icall ) {                // Loop over icall
    CIB = cells.begin()+ioffset;                                //  Set begin iterator for target per call
    CIE = cells.begin()+std::min(ioffset+numCell,int(cells.size()));// Set end iterator for target per call
    constHost.push_back(2*R0);                                  //  Copy domain size to GPU buffer
    startTimer("Get list     ");                                //  Start timer
    Lists listL2P(cells.size());                                //  Define L2P interation list vector
    Maps  flagL2P(cells.size());                                //  Define L2P periodic image flag
    for( CI=CIB; CI!=CIE; ++CI ) {                              //  Loop over cells
      if( CI->NCHILD == 0 ) {                                   //   If cell is a twig evaluate L2P kernel
        listL2P[CI-CI0].push_back(CI);                          //    Push source cell into L2P interaction list
        flagL2P[CI-CI0][CI] |= Icenter;                         //    Flip bit of periodic image flag
        sourceSize[CI] = 2 * NCOEF;                             //    Key : iterator, Value : number of coefs
      }                                                         //   Endif for twig cells
    }                                                           //  End loop over cells topdown
    stopTimer("Get list     ");                                 //  Stop timer
    setSourceCell(false);                                       //  Set source buffer for cells
    setTargetBody(listL2P,flagL2P);                             //  Set target buffer for bodies
    selectL2P();                                                //  Select L2P kernel
    getTargetBody(listL2P);                                     //  Get body values from target buffer
    clearBuffers();                                             //  Clear GPU buffers
    ioffset += numCell;                                         //  Increment ioffset
  }                                                             // End loop over icall
}
