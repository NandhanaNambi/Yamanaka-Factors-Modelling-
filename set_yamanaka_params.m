function p = set_yamanaka_params()
    % All parameters bundled in one struct

    p = struct();

    p.a_O = 1;   p.b_O = 0.5;  p.gamma_O = 0.0;
    p.KO_S = 0.5; p.nO_S = 2;
    p.KO_K = 0.5; p.nO_K = 2;
    p.KO_Cd = 0.5; p.nO_Cd = 2;

    p.a_S = 1;   p.b_S = 0.5;  p.gamma_S = 0.0;
    p.KS_O = 0.5; p.nS_O = 2;
    p.KS_N = 0.5; p.nS_N = 2;
    p.KS_G = 0.5; p.nS_G = 2;

    p.a_K = 1;   p.b_K = 0.5;  p.gamma_K = 0.0;
    p.KK_M = 0.5; p.nK_M = 2;

    p.a_M = 1;   p.b_M = 0.5;  p.gamma_M = 0.0;
    p.KM_ext = 0.5; p.nM_ext = 2;
    p.KM_M   = 0.5; p.nM_M   = 2;
    p.M_ext  = 1.0;

    p.a_N = 1;   p.b_N = 0.5;  p.gamma_N = 0.0;
    p.KN_O = 0.5; p.nN_O = 2;
    p.KN_S = 0.5; p.nN_S = 2;
    p.KN_G = 0.5; p.nN_G = 2;
    p.KN_Cdx = 0.5; p.nN_Cdx = 2;

    p.a_G = 1;   p.b_G = 0.5;  p.gamma_G = 0.0;
    p.KG_O = 0.5; p.nG_O = 2;
    p.KG_S = 0.5; p.nG_S = 2;
    p.KG_N = 0.5; p.nG_N = 2;

    p.a_Cdx = 1; p.b_Cdx = 0.5; p.gamma_Cdx = 0.0;
    p.KC_O = 0.5; p.nC_O = 2;
    p.KC_S = 0.5; p.nC_S = 2;

    p.useC  = false;
    p.C_fun = @(t) 0;

end
