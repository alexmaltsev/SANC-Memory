inline void step_cell(double *x, double step, double coupling, int& failures, const Parameters& p) {
 constexpr int total_cells=1,cell_num=0,idx=0;
 constexpr bool bar_on=false;
 double x_temp[29],outI;
 //Index Variables to make life easier: Array_is categorized by blocks of size=total_cells, each block contains the Vms of one parameter across the cells
		int Vm_i = 0 * total_cells;
		int q_i = 1 * total_cells;
		int r_i = 2 * total_cells;
		int fCMi_i = 3 * total_cells;
		int fCMs_i = 4 * total_cells;
		int fCQ_i = 5 * total_cells;
		int fTC_i = 6 * total_cells;
		int fTMC_i = 7 * total_cells;
		int fTMM_i = 8 * total_cells;
		int Ca_jsr_i = 9 * total_cells;
		int Ca_nsr_i = 10 * total_cells;
		int Ca_sub_i = 11 * total_cells;
		int Cai_i = 12 * total_cells;
		int dL_i = 13 * total_cells;
		int fCa_i = 14 * total_cells;
		int fL_i = 15 * total_cells;
		int dT_i = 16 * total_cells;
		int fT_i = 17 * total_cells;
		int paF_i = 18 * total_cells;
		int paS_i = 19 * total_cells;
		int pi_i = 20 * total_cells;
		int n_i = 21 * total_cells;
		int y_i = 22 * total_cells;
		int qa_i = 23 * total_cells;
		int qi_i = 24 * total_cells;
		int I_i = 25 * total_cells;
		int O_i = 26 * total_cells;
		int R1_i = 27 * total_cells;
		int RI_i = 28 * total_cells;
		int I_per_i = 29 * total_cells;
		int GcaL_i = 30 * total_cells;
		int Pup_i = 31 * total_cells;
		int ACH_i = 32 * total_cells;

		double E_K, i_to, i_sus, q_infinity, tau_q;
		double r_infinity, tau_r, i_CaL, i_CaT, E_Na, i_f_Na, i_f_K, i_f;
		double i_st, i_Kr, E_Ks, i_Ks, i_NaK;
		double RTOnF, k32, k43, di, k14, k12, k41, k34, x2, Do, k21, k23, x1, x3, x4, i_NaCa;
		double i_b_Ca, i_b_Na, delta_fTC, delta_fTMC, delta_fTMM, delta_fCMi;
		double i_KACh;
		i_KACh = 0;
		double delta_fCMs, delta_fCQ, j_Ca_dif;
		double V_sub, j_up, V_cell, V_nsr, V_in, j_SRCarel, V_jsr, j_tr, dL_infinity;
		double adVm, alpha_dL, bdVm, beta_dL, tau_dL, fCa_infinity, tau_fCa;
		double fL_infinity, tau_fL, dT_infinity, tau_dT, fT_infinity, tau_fT;
		double pa_infinity, tau_paS, tau_paF, pi_infinity, tau_pi;
		double alpha_n, beta_n, n_infinity, tau_n;
		double y_infinity, tau_y, qa_infinity, alpha_qa, beta_qa, tau_qa;
		double alpha_qi, beta_qi, qi_infinity, tau_qi;
		double kCaSR, koSRCa, kiSRCa, iion;
		double beta, alpha, a_inf; //parameters to calculate IKACh

		// conductances control values
		double g_sus = 0.02;
		double g_to = 0.252;
		double g_CaT = 0.1832;
		double g_Kr = 0.08113973;
		double g_Ks = 0.0259;
		double g_b_Ca = 0.0006;
		double g_b_Na = 0.00486;
		double g_if = 0.15;
		double g_st = 0.003;
		double g_KACh_max = 0.14241818;

		/*
		double g_sus = conductances[cell_num + 0 * total_cells];
		double g_to = conductances[cell_num + 1 * total_cells];
		double g_CaL = conductances[cell_num + 2 * total_cells];
		double g_CaT = conductances[cell_num + 3 * total_cells];
		double g_Kr = conductances[cell_num + 4 * total_cells];
		double g_Ks = conductances[cell_num + 5 * total_cells];
		double g_b_Ca = conductances[cell_num + 6 * total_cells];
		double g_b_Na = conductances[cell_num + 7 * total_cells];
		double g_if = conductances[cell_num + 8 * total_cells];
		double g_st = conductances[cell_num + 9 * total_cells];
		*/

		double Cm = 32; double CM_tot = 0.045; double CQ_tot = 10.0; double TC_tot = 0.031; double TMC_tot = 0.062; double
			kb_CM = 0.542; double kb_CQ = 0.445; double kb_TC = 0.446; double kb_TMC = 0.00751; double kb_TMM = 0.751; double
			kf_CM = 227.7; double kf_CQ = 0.534; double kf_TC = 88.8; double kf_TMC = 227.7; double kf_TMM = 2.277; double
			Km_fCa = 0.00035; double alpha_fCa = 0.021; double E_CaL = 45.0; double E_CaT = 45.0; double K1ni = 395.3; double
			K1no = 1628.0; double K2ni = 2.289; double K2no = 561.4; double K3ni = 26.44; double K3no = 4.663; double Kci =
			0.0207; double Kcni = 26.44; double Kco = 3.663; double Qci = 0.1369; double Qco = 0.0; double Qn = 0.4315; double
			kNaCa = 187.5; double Km_Kp = 1.4; double Km_Nap = 14.0; double i_NaK_max = 2.88; double VIf_half = -64.0; double
			E_st = 37.4;  double If_Shift_ACh_max = 7.2; double n_If = 0.69; double K_05If = 1.26e-2; double
			Pup_ACh_block_max = 0.7; double K_05Pup_Ach = 0.09;

		double K_up = 0.0006; double tau_dif_Ca = 0.04; double tau_tr = 40.0; double EC50_SR = 0.45; double
			HSR = 2.5; double MaxSR = 15.0; double MinSR = 1.0; double kiCa = 0.5; double kim = 0.005; double koCa = 10.0; double
			kom = 0.06; double ks = 0.; /* SR release disabled */ double Cao = 2.0; double F = 96485.0; double Ki = 140.0; double Ko = 5.4; double L_cell
			= 70.0; double L_sub = 0.02; double Mgi = 2.5; double Nai = 10.0; double Nao = 140.0; double R2 = 8314.4; double R_cell
			= 4.0; double T = 310.15; double V_in_part = 0.46; double V_jsr_part = 0.0012; double V_nsr_part = 0.0116;


        g_Kr*=p.kr;
        kNaCa*=p.ncx;
        g_to*=p.other;
        g_sus*=p.other;
        g_Ks*=p.other;
        i_NaK_max*=p.other;
        g_CaT*=p.cat;
        g_if*=p.gf;
        g_b_Na*=p.bna;
        g_b_Ca*=p.bca;
        g_st*=p.st;
        V_nsr_part*=p.volume;
        double P_up = x[cell_num + Pup_i];
		double g_CaL = x[cell_num + GcaL_i];
		double Ach_C = x[cell_num + ACH_i];

		bool scan = false;
		if (scan) {
			double G_step = 0.0025;
			double P_step = 0.2 / 1000;
			int orig_x = 98; // originally 97 but added 1 to account for 12 extra sims in 77x77 grid
			double G_start = 0.28;

			// Convert the index into x and y coordinates for the original grid
			int x = idx % orig_x;
			int y = static_cast<int>(floor(static_cast<double>(idx) / orig_x));

			// Calculate the P and G values based on the original grid coordinates
			P_up = y * P_step;
			g_CaL = G_start + x * G_step;

			Ach_C = 0.1;
		}

		if (bar_on) {
			VIf_half = -56.2; //BAR
		}
		if (bar_on) {
			g_Kr = 0.1217096; //BAR
		}
		if (bar_on) {
			P_up *= 2.0; //BAR
			g_CaL *= 1.75; //BAR
			Ach_C = 0.0; //BAR
		}



		double ICaL_ACh_block = 0;
		double Pup_ACh_block = 0;
		double If_Shift_ACh = 0;
		if (Ach_C != 0 && !bar_on) {
			ICaL_ACh_block = pow(Ach_C, 0.348) / (pow(2921, 0.348) + pow(Ach_C, 0.348));
			Pup_ACh_block = (Pup_ACh_block_max * Ach_C) / (K_05Pup_Ach + Ach_C);
			beta = 0.001 * 12.32 / (1 + 4.2 / Ach_C); //per ms, ACh_C in uM
			If_Shift_ACh = If_Shift_ACh_max * pow(Ach_C, n_If) / (pow(K_05If, n_If) + pow(Ach_C, n_If));
		}

		/*statevar i = [q ,r ,Vm ,fCMi ,fCMs ,fCQ ,fTC ,fTMC ,fTMM ,Ca jsr ,Ca nsr ,Ca sub ,Cai , dL ,fCa ,fL ,dT ,fT ,paF ,paS ,pi ,n ,y ,qa ,qi ,I ,O ,R1 ,RI ];*/
		///START
		E_K = R2 * T / F * log(Ko / Ki);
		i_to = Cm * g_to * (x[cell_num + Vm_i] - E_K) * (x[cell_num + q_i]) * (x[cell_num + r_i]);
		i_sus = Cm * g_sus * (x[cell_num + Vm_i] - E_K) * (x[cell_num + r_i]);

		q_infinity = 1 / (1 + exp((x[cell_num + Vm_i] + 49) / 13));
		tau_q = 6.06 + 39.102 / (0.57 * exp(-0.08 * (x[cell_num + Vm_i] + 44)) + 0.065 * exp(0.1 * (x[cell_num + Vm_i] + 45.93)));

		r_infinity = 1 / (1 + exp(-(x[cell_num + Vm_i] - 19.3) / 15));
		tau_r = 2.75352 + 14.40516 / (1.037 * exp(0.09 * (x[cell_num + Vm_i] + 30.61)) + 0.369 * exp(-0.12 * (x[cell_num + Vm_i] + 23.84)));

		i_CaL = Cm * g_CaL * (x[cell_num + Vm_i] - E_CaL) * x[cell_num + dL_i] * x[cell_num + fL_i] * x[cell_num + fCa_i];

		i_CaL = i_CaL * (1 - ICaL_ACh_block);

		i_CaT = Cm * g_CaT * (x[cell_num + Vm_i] - E_CaT) * x[cell_num + dT_i] * x[cell_num + fT_i];

		E_Na = R2 * T / F * log(Nao / Nai);
		i_f_Na = Cm * 0.3833 * g_if * (x[cell_num + Vm_i] - E_Na) * pow(x[cell_num + y_i], 2.0);
		i_f_K = Cm * 0.6167 * g_if * (x[cell_num + Vm_i] - E_K) * pow(x[cell_num + y_i], 2.0);
		i_f = i_f_Na + i_f_K;

		i_st = Cm * g_st * (x[cell_num + Vm_i] - E_st) * x[cell_num + qa_i] * x[cell_num + qi_i];

		i_Kr = Cm * g_Kr * (x[cell_num + Vm_i] - E_K) * (0.6 * x[cell_num + paF_i] + 0.4 * x[cell_num + paS_i]) * x[cell_num + pi_i];

		E_Ks = R2 * T / F * log((Ko + 0.12 * Nao) / (Ki + 0.12 * Nai));
		i_Ks = Cm * g_Ks * (x[cell_num + Vm_i] - E_Ks) * pow(x[cell_num + n_i], 2.0);

		i_NaK = Cm * i_NaK_max / ((1 + pow((Km_Kp / Ko), 1.2)) * (1 + pow((Km_Nap / Nai), 1.3)) * (1 + exp(-(x[cell_num + Vm_i] - E_Na + 120.0) / 30.0)));

		RTOnF = R2 * T / F;
		k32 = exp(Qn * x[cell_num + Vm_i] / (2 * RTOnF));
		k43 = Nai / (K3ni + Nai);
		di = 1 + x[cell_num + Ca_sub_i] / Kci * (1 + exp(-Qci * x[cell_num + Vm_i] / RTOnF) + Nai / Kcni) + Nai / K1ni * (1 + Nai / K2ni * (1 + Nai / K3ni));
		k14 = Nai / K1ni * Nai / K2ni * (1 + Nai / K3ni) * exp(Qn * x[cell_num + Vm_i] / (2 * RTOnF)) / di;
		k12 = x[cell_num + Ca_sub_i] / Kci * exp(-Qci * x[cell_num + Vm_i] / RTOnF) / di;
		k41 = exp(-Qn * x[cell_num + Vm_i] / (2 * RTOnF));
		k34 = Nao / (K3no + Nao);
		x2 = k32 * k43 * (k14 + k12) + k41 * k12 * (k34 + k32);
		Do = 1 + Cao / Kco * (1 + exp(Qco * x[cell_num + Vm_i] / RTOnF)) + Nao / K1no * (1 + Nao / K2no * (1 + Nao / K3no));
		k21 = Cao / Kco * exp(Qco * x[cell_num + Vm_i] / RTOnF) / Do;
		k23 = Nao / K1no * Nao / K2no * (1 + Nao / K3no) * exp(-Qn * x[cell_num + Vm_i] / (2 * RTOnF)) / Do;
		x1 = k41 * k34 * (k23 + k21) + k21 * k32 * (k43 + k41);
		x3 = k14 * k43 * (k23 + k21) + k12 * k23 * (k43 + k41);
		x4 = k23 * k34 * (k14 + k12) + k14 * k21 * (k34 + k32);
		i_NaCa = Cm * kNaCa * (x2 * k21 - x1 * k12) / (x1 + x2 + x3 + x4);

		i_b_Ca = Cm * g_b_Ca * (x[cell_num + Vm_i] - E_CaL);
		i_b_Na = Cm * g_b_Na * (x[cell_num + Vm_i] - E_Na);

		if (Ach_C != 0) {
			alpha = 0.001 * 17 * exp(0.0133 * (x[cell_num + Vm_i] + 40)); ////per ms, V in mV
			a_inf = beta / (alpha + beta); // dimensionless
			i_KACh = a_inf * Cm * g_KACh_max * (x[cell_num + Vm_i] - E_K); // in pA
		}

		delta_fTC = kf_TC * x[cell_num + Cai_i] * (1 - x[cell_num + fTC_i]) - kb_TC * x[cell_num + fTC_i];
		delta_fTMC = kf_TMC * x[cell_num + Cai_i] * (1 - (x[cell_num + fTMC_i] + x[cell_num + fTMM_i])) - kb_TMC * x[cell_num + fTMC_i];
		delta_fTMM = kf_TMM * Mgi * (1 - (x[cell_num + fTMC_i] + x[cell_num + fTMM_i])) - kb_TMM * x[cell_num + fTMM_i];
		delta_fCMi = kf_CM * x[cell_num + Cai_i] * (1 - x[cell_num + fCMi_i]) - kb_CM * x[cell_num + fCMi_i];
		delta_fCMs = kf_CM * x[cell_num + Ca_sub_i] * (1 - x[cell_num + fCMs_i]) - kb_CM * x[cell_num + fCMs_i];

		delta_fCQ = kf_CQ * x[cell_num + Ca_jsr_i] * (1 - x[cell_num + fCQ_i]) - kb_CQ * x[cell_num + fCQ_i];
		j_Ca_dif = (x[cell_num + Ca_sub_i] - x[cell_num + Cai_i]) / tau_dif_Ca;

		V_sub = 0.001 * 2 * M_PI * L_sub * (R_cell - L_sub / 2) * L_cell; //pi=M PI

		j_up = P_up * (1 - Pup_ACh_block) / (1 + K_up / x[cell_num + Cai_i]);

		//double Cai = 0.0001;

		V_cell = 0.001 * M_PI * pow(R_cell, 2.0) * L_cell;
		V_nsr = V_nsr_part * V_cell;
		V_in = V_in_part * V_cell - V_sub;


		j_SRCarel = ks * x[cell_num + O_i] * (x[cell_num + Ca_jsr_i] - x[cell_num + Ca_sub_i]);

		//if j_SRCarel is less than 0 then make 0
		if (j_SRCarel < 0) {
			j_SRCarel = 0;
		}


		V_jsr = V_jsr_part * V_cell;
		j_tr = (x[cell_num + Ca_nsr_i] - x[cell_num + Ca_jsr_i]) / tau_tr;
		dL_infinity = 1 / (1 + exp(-(x[cell_num + Vm_i] + 13.5) / 6));

		if (x[cell_num + Vm_i] == -35) {
			adVm = -35.00001;
		}
		else if (x[cell_num + Vm_i] == 0) {
			adVm = 0.00001;
		}
		else {
			adVm = x[cell_num + Vm_i];
		}

		alpha_dL = -0.02839 * (adVm + 35) / (exp(-(adVm + 35) / 2.5) - 1) - 0.0849 * adVm / (exp(-adVm / 4.8) - 1);
		if (x[cell_num + Vm_i] == 5) {
			bdVm = 5.00001;
		}
		else {
			bdVm = x[cell_num + Vm_i];
		}
		beta_dL = 0.01143 * (bdVm - 5) / (exp((bdVm - 5) / 2.5) - 1);
		tau_dL = 1 / (alpha_dL + beta_dL);
		fCa_infinity = Km_fCa / (Km_fCa + x[cell_num + Ca_sub_i]);
		tau_fCa = fCa_infinity / alpha_fCa;
		fL_infinity = 1 / (1 + exp((x[cell_num + Vm_i] + 35) / 7.3));
		tau_fL = 44.3 + 257.1 * exp(-pow(((x[cell_num + Vm_i] + 32.5) / 13.9), (double)2));

		dT_infinity = 1.0 / (1 + exp(-(x[cell_num + Vm_i] + 26.3) / 6));
		tau_dT = 1 / (1.068 * exp((x[cell_num + Vm_i] + 26.3) / 30) + 1.068 * exp(-(x[cell_num + Vm_i] + 26.3) / 30));
		fT_infinity = 1 / (1 + exp((x[cell_num + Vm_i] + 61.7) / 5.6));
		tau_fT = 1 / (0.0153 * exp(-(x[cell_num + Vm_i] + 61.7) / 83.3) + 0.015 * exp((x[cell_num + Vm_i] + 61.7) / 15.38));

		pa_infinity = 1 / (1 + exp(-(x[cell_num + Vm_i] + 23.2) / 10.6));
		tau_paS = 0.84655354 / (0.0042 * exp(x[cell_num + Vm_i] / 17) + 0.00015 * exp(-x[cell_num + Vm_i] / 21.6));
		tau_paF = 0.84655354 / (0.0372 * exp(x[cell_num + Vm_i] / 15.9) + 0.00096 * exp(-x[cell_num + Vm_i] / 22.5));
		pi_infinity = 1 / (1 + exp((x[cell_num + Vm_i] + 28.6) / 17.1));
		tau_pi = 1 / (0.1 * exp(-x[cell_num + Vm_i] / 54.645) + 0.656 * exp(x[cell_num + Vm_i] / 106.157));

		alpha_n = 0.014 / (1 + exp(-(x[cell_num + Vm_i] - 40) / 9));
		beta_n = 0.001 * exp(-x[cell_num + Vm_i] / 45);
		n_infinity = alpha_n / (alpha_n + beta_n);
		tau_n = 1 / (alpha_n + beta_n);

		y_infinity = 1 / (1 + exp((x[cell_num + Vm_i] - VIf_half + If_Shift_ACh) / 13.5));  // A positive shift makes the half-activation voltage more negative.
		tau_y = 0.7166529 / (exp(-(x[cell_num + Vm_i] + 386.9) / 45.302) + exp((x[cell_num + Vm_i] - 73.08) / 19.231));

		qa_infinity = 1 / (1 + exp(-(x[cell_num + Vm_i] + 57) / 5));
		alpha_qa = 1 / (0.15 * exp(-x[cell_num + Vm_i] / 11) + 0.2 * exp(-x[cell_num + Vm_i] / 700));
		beta_qa = 1 / (16 * exp(x[cell_num + Vm_i] / 8) + 15 * exp(x[cell_num + Vm_i] / 50));
		tau_qa = 1 / (alpha_qa + beta_qa);
		alpha_qi = 1 / (3100 * exp(x[cell_num + Vm_i] / 13) + 700 * exp(x[cell_num + Vm_i] / 70));
		beta_qi = 1 / (95 * exp(-x[cell_num + Vm_i] / 10) + 50 * exp(-x[cell_num + Vm_i] / 700)) + 0.000229 / (1 + exp(-x[cell_num + Vm_i] / 5));
		qi_infinity = alpha_qi / (alpha_qi + beta_qi);
		tau_qi = 6.65 / (alpha_qi + beta_qi);
		kCaSR = MaxSR - (MaxSR - MinSR) / (1 + pow((EC50_SR / x[cell_num + Ca_jsr_i]), HSR));
		koSRCa = koCa / kCaSR;
		kiSRCa = kiCa * kCaSR;

		iion = i_CaL + i_CaT + i_f + i_st + i_Kr + i_Ks + i_to + i_sus + i_NaK + i_NaCa + i_b_Ca + i_b_Na + i_KACh + x[cell_num + I_per_i]; //ADD NOISE NEW
		outI = iion;

		// differential equations
		if (!isinf(x[cell_num + q_i] + step * ((q_infinity - x[cell_num + q_i]) / tau_q)) && !isnan(x[cell_num + q_i] + step * ((q_infinity - x[cell_num + q_i]) / tau_q))) {
			x_temp[cell_num + q_i] = x[cell_num + q_i] + step * ((q_infinity - x[cell_num + q_i]) / tau_q);
		}
		else { ++failures; x_temp[cell_num + q_i] = x[cell_num + q_i]; }

		if (!isinf(x[cell_num + r_i] + step * ((r_infinity - x[cell_num + r_i]) / tau_r)) && !isnan(x[cell_num + r_i]
			+ step * ((r_infinity - x[cell_num + r_i]) / tau_r))) {
			x_temp[cell_num + r_i] = x[cell_num + r_i] + step * ((r_infinity - x[cell_num + r_i]) / tau_r);
		}
		else { ++failures; x_temp[cell_num + r_i] = x[cell_num + r_i]; }

		if (!isinf(x[cell_num + fCMi_i] + step * (delta_fCMi)) && !isnan(x[cell_num + fCMi_i] + step * (delta_fCMi))) {
			x_temp[cell_num + fCMi_i] = x[cell_num + fCMi_i] + step * (delta_fCMi);
		}
		else { ++failures; x_temp[cell_num + fCMi_i] = x[cell_num + fCMi_i]; }

		if (!isinf(x[cell_num + fCMs_i] + step * (delta_fCMs)) && !isnan(x[cell_num + fCMs_i] +
			step * (delta_fCMs))) {
			x_temp[cell_num + fCMs_i] = x[cell_num + fCMs_i] + step * (delta_fCMs);
		}
		else { ++failures; x_temp[cell_num + fCMs_i] = x[cell_num + fCMs_i]; }

		if (!isinf(x[cell_num + fCQ_i] + step * (delta_fCQ)) && !isnan(x[cell_num + fCQ_i] + step * (delta_fCQ))) {
			x_temp[cell_num + fCQ_i] = x[cell_num + fCQ_i] + step * (delta_fCQ);
		}
		else { ++failures; x_temp[cell_num + fCQ_i] = x[cell_num + fCQ_i]; }

		if (!isinf(x[cell_num + fTC_i] + step * ((delta_fTC))) && !isnan(x[cell_num + dL_i] + step * ((delta_fTC)))) {
			x_temp[cell_num + fTC_i] = x[cell_num + fTC_i] + step * (delta_fTC);
		}
		else { ++failures; x_temp[cell_num + fTC_i] = x[cell_num + fTC_i]; }

		if (!isinf(x[cell_num + fTMC_i] + step * (delta_fTMC)) && !isnan(x[cell_num + fTMC_i] +
			step * (delta_fTMC))) {
			x_temp[cell_num + fTMC_i] = x[cell_num + fTMC_i] + step * (delta_fTMC);
		}
		else { ++failures; x_temp[cell_num + fTMC_i] = x[cell_num + fTMC_i]; }

		if (!isinf(x[cell_num + fTMM_i] + step * (delta_fTMM)) && !isnan(x[cell_num + fTMM_i] +
			step * (delta_fTMM))) {
			x_temp[cell_num + fTMM_i] = x[cell_num + fTMM_i] + step * (delta_fTMM);
		}
		else { ++failures; x_temp[cell_num + fTMM_i] = x[cell_num + fTMM_i]; }

		if (!isinf(x[cell_num + Ca_jsr_i] + step * (j_tr - (j_SRCarel + CQ_tot * delta_fCQ))) &&
			!isnan(x[cell_num + Ca_jsr_i] + step * (j_tr - (j_SRCarel + CQ_tot * delta_fCQ)))) {
			x_temp[cell_num + Ca_jsr_i] = x[cell_num + Ca_jsr_i] + step * (j_tr - (j_SRCarel + CQ_tot * delta_fCQ));
		}
		else { ++failures; x_temp[cell_num + Ca_jsr_i] = x[cell_num + Ca_jsr_i]; }

		if (!isinf(x[cell_num + Ca_nsr_i] + step * (j_up - j_tr * V_jsr / V_nsr)) && !isnan(x[cell_num + Ca_nsr_i] + step * (j_up - j_tr * V_jsr / V_nsr))) {
			x_temp[cell_num + Ca_nsr_i] = x[cell_num + Ca_nsr_i] + step * (j_up - j_tr * V_jsr / V_nsr);
		}
		else { ++failures; x_temp[cell_num + Ca_nsr_i] = x[cell_num + Ca_nsr_i]; }

		if (!isinf(x[cell_num + Ca_sub_i] + step * ((j_SRCarel * V_jsr / V_sub - ((i_CaL + i_CaT + i_b_Ca - 2 * i_NaCa) / (2 * F * V_sub) + j_Ca_dif + CM_tot * delta_fCMs))))
			&& !isnan(x[cell_num + Ca_sub_i] + step * (
				(j_SRCarel * V_jsr / V_sub - ((i_CaL + i_CaT + i_b_Ca - 2 * i_NaCa)
					/ (2 * F * V_sub) + j_Ca_dif + CM_tot * delta_fCMs))))) {
			x_temp[cell_num + Ca_sub_i] = x[cell_num + Ca_sub_i] + step * ((j_SRCarel * V_jsr / V_sub - ((i_CaL + i_CaT + i_b_Ca - 2 * i_NaCa) /
				(2 * F * V_sub) + j_Ca_dif + CM_tot * delta_fCMs)));
		}
		else { ++failures; x_temp[cell_num + Ca_sub_i] = x[cell_num + Ca_sub_i]; }

		if (!isinf(x[cell_num + Cai_i] + step * ((j_Ca_dif * V_sub - j_up * V_nsr) / V_in - (CM_tot * delta_fCMi + TC_tot * delta_fTC
			+ TMC_tot * delta_fTMC))) && !isnan(x[cell_num + Cai_i] + step * ((j_Ca_dif * V_sub - j_up * V_nsr) / V_in - (CM_tot * delta_fCMi +
				TC_tot * delta_fTC
				+ TMC_tot * delta_fTMC)))) {
			x_temp[cell_num + Cai_i] = x[cell_num + Cai_i] + step * ((j_Ca_dif * V_sub - j_up * V_nsr) / V_in - (CM_tot * delta_fCMi
				+ TC_tot * delta_fTC + TMC_tot * delta_fTMC));
		}
		else { ++failures; x_temp[cell_num + Cai_i] = x[cell_num + Cai_i]; }
		if (!isinf(x[cell_num + dL_i] + step * ((dL_infinity - x[cell_num + dL_i]) / tau_dL)) && !isnan(
			x[cell_num + dL_i] + step * ((dL_infinity - x[cell_num + dL_i]) / tau_dL))) {
			x_temp[cell_num + dL_i] = x[cell_num + dL_i] + step * ((dL_infinity - x[cell_num + dL_i]) / tau_dL);
		}
		else { ++failures; x_temp[cell_num + dL_i] = x[cell_num + dL_i]; }

		if (!isinf(x[cell_num + fCa_i] + step * ((fCa_infinity - x[cell_num + fCa_i]) / tau_fCa)) && !isnan(x[cell_num + fCa_i] + step * (
			(fCa_infinity - x[cell_num + fCa_i]) / tau_fCa))) {
			x_temp[cell_num + fCa_i] = x[cell_num + fCa_i] + step * ((fCa_infinity - x[cell_num + fCa_i]) / tau_fCa);
		}
		else { ++failures; x_temp[cell_num + fCa_i] = x[cell_num + fCa_i]; }

		if (!isinf(x[cell_num + fL_i] + step * ((fL_infinity - x[cell_num + fL_i]) / tau_fL)) && !isnan(x[cell_num + fL_i] + step * (
			(fL_infinity - x[cell_num + fL_i]) / tau_fL))) {
			x_temp[cell_num + fL_i] = x[cell_num + fL_i] + step * ((fL_infinity - x[cell_num + fL_i]) / tau_fL);
		}
		else { ++failures; x_temp[cell_num + fL_i] = x[cell_num + fL_i]; }

		if (!isinf(x[cell_num + dT_i] + step * ((dT_infinity - x[cell_num + dT_i]) / tau_dT)) && !isnan(x[cell_num + dT_i] + step * (
			(dT_infinity - x[cell_num + dT_i]) / tau_dT))) {
			x_temp[cell_num + dT_i] = x[cell_num + dT_i] + step * ((dT_infinity - x[cell_num + dT_i]) / tau_dT);
		}
		else { ++failures; x_temp[cell_num + dT_i] = x[cell_num + dT_i]; }

		if (!isinf(x[cell_num + fT_i] + step * ((fT_infinity - x[cell_num + fT_i]) / tau_fT)) && !isnan(x[cell_num + fT_i] + step * (
			(fT_infinity - x[cell_num + fT_i]) / tau_fT))) {
			x_temp[cell_num + fT_i] = x[cell_num + fT_i] + step * ((fT_infinity - x[cell_num + fT_i]) / tau_fT);
		}
		else { ++failures; x_temp[cell_num + fT_i] = x[cell_num + fT_i]; }

		if (!isinf(x[cell_num + paF_i] + step * ((pa_infinity - x[cell_num + paF_i]) / tau_paF)) && !isnan(x[cell_num + paF_i] + step * (
			(pa_infinity - x[cell_num + paF_i]) / tau_paF))) {
			x_temp[cell_num + paF_i] = x[cell_num + paF_i] + step * ((pa_infinity - x[cell_num + paF_i]) / tau_paF);
		}
		else { ++failures; x_temp[cell_num + paF_i] = x[cell_num + paF_i]; }

		if (!isinf(x[cell_num + paS_i] + step * ((pa_infinity - x[cell_num + paS_i]) / tau_paS)) && !isnan(x[cell_num + paS_i] + step * (
			(pa_infinity - x[cell_num + paS_i]) / tau_paS))) {
			x_temp[cell_num + paS_i] = x[cell_num + paS_i] + step * ((pa_infinity - x[cell_num + paS_i]) / tau_paS);
		}
		else { ++failures; x_temp[cell_num + paS_i] = x[cell_num + paS_i]; }

		if (!isinf(x[cell_num + pi_i] + step * ((pi_infinity - x[cell_num + pi_i]) / tau_pi)) && !isnan(x[cell_num + pi_i] + step * (
			(pi_infinity - x[cell_num + pi_i]) / tau_pi))) {
			x_temp[cell_num + pi_i] = x[cell_num + pi_i] + step * ((pi_infinity - x[cell_num + pi_i]) / tau_pi);
		}
		else { ++failures; x_temp[cell_num + pi_i] = x[cell_num + pi_i]; }

		if (!isinf(x[cell_num + n_i] + step * ((n_infinity - x[cell_num + n_i]) / tau_n)) && !isnan(x[cell_num + n_i] + step * ((n_infinity -
			x[cell_num + n_i]) / tau_n))) {
			x_temp[cell_num + n_i] = x[cell_num + n_i] + step * ((n_infinity - x[cell_num + n_i]) / tau_n);
		}
		else { ++failures; x_temp[cell_num + n_i] = x[cell_num + n_i]; }
		if (!isinf(x[cell_num + y_i] + step * ((y_infinity - x[cell_num + y_i]) / tau_y)) && !isnan(x[cell_num + y_i] + step * ((y_infinity -
			x[cell_num + y_i]) / tau_y))) {
			x_temp[cell_num + y_i] = x[cell_num + y_i] + step * ((y_infinity - x[cell_num + y_i]) / tau_y);
		}
		else { ++failures; x_temp[cell_num + y_i] = x[cell_num + y_i]; }

		if (!isinf(x[cell_num + qa_i] + step * ((qa_infinity - x[cell_num + qa_i]) / tau_qa)) && !isnan(
			x[cell_num + qa_i] + step * ((qa_infinity - x[cell_num + qa_i]) / tau_qa))) {
			x_temp[cell_num + qa_i] = x[cell_num + qa_i] + step * ((qa_infinity - x[cell_num + qa_i]) / tau_qa);
		}
		else { ++failures; x_temp[cell_num + qa_i] = x[cell_num + qa_i]; }

		if (!isinf(x[cell_num + qi_i] + step * ((qi_infinity - x[cell_num + qi_i]) / tau_qi)) && !isnan(
			x[cell_num + qi_i] + step * ((qi_infinity - x[cell_num + qi_i]) / tau_qi))) {
			x_temp[cell_num + qi_i] = x[cell_num + qi_i] + step * ((qi_infinity - x[cell_num + qi_i]) / tau_qi);
		}
		else { ++failures; x_temp[cell_num + qi_i] = x[cell_num + qi_i]; }

		if (!isinf(x[cell_num + I_i] + step * (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i] - (kom * x[cell_num + I_i] -
			koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i]))) && !isnan(x[cell_num + I_i] + step * (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i]
				- kim * x[cell_num + I_i] - (kom * x[cell_num + I_i] - koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i])))) {
			x_temp[cell_num + I_i] = x[cell_num + I_i] + step * (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i] -
				(kom * x[cell_num + I_i] - koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i]));
		}
		else { ++failures; x_temp[cell_num + I_i] = x[cell_num + I_i]; }

		if (!isinf(x[cell_num + O_i] + step * (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] -
			kom * x[cell_num + O_i] - (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i]))) && !isnan(x[cell_num + O_i]
				+ step * (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i]
					- kom * x[cell_num + O_i] - (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i])))) {
			x_temp[cell_num + O_i] = x[cell_num + O_i] + step * (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] - kom * x[cell_num + O_i] -
				(kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i]));
		}

		else { ++failures; x_temp[cell_num + O_i] = x[cell_num + O_i]; }

		if (!isinf(x[cell_num + R1_i] + step * (
			kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i] - (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] -
				kom * x[cell_num + O_i]))) && !isnan(x[cell_num + R1_i] + step * (kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i] -
					(koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] - kom * x[cell_num + O_i])))) {
			x_temp[cell_num + R1_i] = x[cell_num + R1_i] + step * (
				kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i] - (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] -
					kom * x[cell_num + O_i]));
		}
		else { ++failures; x_temp[cell_num + R1_i] = x[cell_num + R1_i]; }

		if (!isinf(x[cell_num + RI_i] + step * (kom * x[cell_num + I_i] -
			koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i] - (kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i])
			))
			&& !isnan(x[cell_num + RI_i] + step * (kom * x[cell_num + I_i] -
				koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i] - (kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i])
				))) {
			x_temp[cell_num + RI_i] = x[cell_num + RI_i] + step * (kom * x[cell_num + I_i] - koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i] -
				(kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i]));
		}
		else { ++failures; x_temp[cell_num + RI_i] = x[cell_num + RI_i]; }


 double newv=x[0]+step*(coupling-outI/Cm);
 if(isfinite(newv)) x[0]=newv; else ++failures;

 for(int k=1;k<29;k++) x[k]=x_temp[k];
}
