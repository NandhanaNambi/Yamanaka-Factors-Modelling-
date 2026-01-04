% File: yamanaka_ode.m
% ODE model for OSKM + NANOG + GATA6 + CDX2
% X = [OCT4; SOX2; KLF4; MYC; NANOG; GATA6; CDX2]

function dXdt = yamanaka_ode(t, X, p)

    % Unpack state variables
    O   = X(1);
    S   = X(2);
    K   = X(3);
    M   = X(4);
    N   = X(5);
    G   = X(6);
    Cdx = X(7);

    % (Optional) slow cell-cycle/chromatin variable C
    if isfield(p, 'useC') && p.useC
        C = p.C_fun(t);   % user-defined function of time
    else
        C = 0;            % no modulation by default
    end

    %------------- Helper: Hill activation/repression -----------------
    H_act = @(x, K, n) (x.^n) ./ (K.^n + x.^n + eps);
    H_rep = @(x, K, n) (K.^n) ./ (K.^n + x.^n + eps);

    %------------- Unpack parameters ----------------------------------
    % Example: OCT4 activated by (SOX2, KLF4) and repressed by CDX2
    a_O   = p.a_O  * (1 + p.gamma_O * C);  % modulation by C
    b_O   = p.b_O;
    KO_S  = p.KO_S;   nO_S  = p.nO_S;
    KO_K  = p.KO_K;   nO_K  = p.nO_K;
    KO_Cd = p.KO_Cd;  nO_Cd = p.nO_Cd;

    % Similarly for other genes...
    a_S   = p.a_S  * (1 + p.gamma_S * C);
    b_S   = p.b_S;
    a_K   = p.a_K  * (1 + p.gamma_K * C);
    b_K   = p.b_K;
    a_M   = p.a_M  * (1 + p.gamma_M * C);
    b_M   = p.b_M;
    a_N   = p.a_N  * (1 + p.gamma_N * C);
    b_N   = p.b_N;
    a_G   = p.a_G  * (1 + p.gamma_G * C);
    b_G   = p.b_G;
    a_Cdx = p.a_Cdx * (1 + p.gamma_Cdx * C);
    b_Cdx = p.b_Cdx;

    %------------- Regulatory logic -----------------------------------

    % OCT4: activated by SOX2 & KLF4, repressed by CDX2
    act_O = H_act(S,  KO_S,  nO_S) .* H_act(K, KO_K, nO_K);
    rep_O = H_rep(Cdx, KO_Cd, nO_Cd);
    dOdt  = a_O * act_O .* rep_O - b_O * O;

    % SOX2: activated by OCT4 & NANOG, repressed by GATA6
    KS_O  = p.KS_O;   nS_O  = p.nS_O;
    KS_N  = p.KS_N;   nS_N  = p.nS_N;
    KS_G  = p.KS_G;   nS_G  = p.nS_G;
    act_S = H_act(O, KS_O, nS_O) .* H_act(N, KS_N, nS_N);
    rep_S = H_rep(G, KS_G, nS_G);
    dSdt  = a_S * act_S .* rep_S - b_S * S;

    % KLF4: activated by MYC (simplified)
    KK_M  = p.KK_M;   nK_M = p.nK_M;
    act_K = H_act(M, KK_M, nK_M);
    dKdt  = a_K * act_K - b_K * K;

    % MYC: driven externally (OSKM overexpression) + some self-activation
    KM_ext = p.KM_ext;   nM_ext = p.nM_ext;
    KM_M   = p.KM_M;     nM_M   = p.nM_M;
    ext_input = p.M_ext;   % e.g., constant OSKM overexpression
    act_M = H_act(ext_input, KM_ext, nM_ext) .* H_act(M, KM_M, nM_M);
    dMdt  = a_M * act_M - b_M * M;

    % NANOG: activated by OCT4 & SOX2, repressed by GATA6/CDX2
    KN_O   = p.KN_O;    nN_O   = p.nN_O;
    KN_S   = p.KN_S;    nN_S   = p.nN_S;
    KN_G   = p.KN_G;    nN_G   = p.nN_G;
    KN_Cdx = p.KN_Cdx;  nN_Cdx = p.nN_Cdx;
    act_N  = H_act(O, KN_O, nN_O) .* H_act(S, KN_S, nN_S);
    rep_N  = H_rep(G, KN_G, nN_G) .* H_rep(Cdx, KN_Cdx, nN_Cdx);
    dNdt   = a_N * act_N .* rep_N - b_N * N;

    % GATA6: repressed by pluripotency factors (O/S/N)
    KG_O = p.KG_O;  nG_O = p.nG_O;
    KG_S = p.KG_S;  nG_S = p.nG_S;
    KG_N = p.KG_N;  nG_N = p.nG_N;
    rep_G = H_rep(O, KG_O, nG_O) .* H_rep(S, KG_S, nG_S) .* H_rep(N, KG_N, nG_N);
    dGdt  = a_G * rep_G - b_G * G;

    % CDX2: antagonized by OCT4/SOX2
    KC_O = p.KC_O;  nC_O = p.nC_O;
    KC_S = p.KC_S;  nC_S = p.nC_S;
    rep_Cdx = H_rep(O, KC_O, nC_O) .* H_rep(S, KC_S, nC_S);
    dCdxdt  = a_Cdx * rep_Cdx - b_Cdx * Cdx;

    % Pack derivatives
    dXdt = [dOdt;
            dSdt;
            dKdt;
            dMdt;
            dNdt;
            dGdt;
            dCdxdt];
end
