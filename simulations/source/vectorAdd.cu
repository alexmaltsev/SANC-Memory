#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "device_launch_parameters.h"
#include <curand.h>
#include <curand_kernel.h>
#include <time.h>
#include <cuda.h>
#include <algorithm>
#include <vector>
#include <iostream>
#include <string>
#include <fstream> 
#include <sstream>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <cuda_runtime.h>

using namespace std;

#define M_PI 3.14159265358979323846 /* pi */

#define CUDA_CHECK_OR_RETURN(call) do { \
	cudaError_t cuda_status = (call); \
	if (cuda_status != cudaSuccess) { \
		std::cerr << "CUDA error from " << #call << ": " << cudaGetErrorString(cuda_status) << std::endl; \
		return EXIT_FAILURE; \
	} \
} while (0)

__global__ void initCurand(curandState* state, unsigned long seed) {
	int idx = blockIdx.x * 256 + threadIdx.x;
	curand_init(seed, idx, 0, &state[idx]);
	__syncthreads();
}

__global__ void initialConditions(double* vars, int num_param, int num_cells, int cells_per_thread, double* gCal_arr, double* Pup_arr, double* ACH_arr) {

	double Vm = -65;
	double q = 1;
	double r = 0;
	double fCMi = 0.042;
	double fCMs = 0.089;
	double fCQ = 0.032;
	double fTC = 0.02;
	double fTMC = 0.22;
	double fTMM = 0.69;
	double Ca_jsr = 0.029;
	double Ca_nsr = 1.35;
	double Ca_sub = 0.000223;
	double Cai = 0.0001;
	double dL = 0;
	double fCa = 1;
	double fL = 1;
	double dT = 0;
	double fT = 1;
	double paF = 0;
	double paS = 0;
	double pi = 1;
	double n = 0;
	double y = 1;
	double qa = 0;
	double qi = 1;
	double I = 1.1e-006;
	double O = 3.4e-006;
	double R1 = 0.7499955;
	double RI = 0.25;
	double I_per = 0;

	double gCal;
	double Pup;
	double ACH;

	// Within each test, the variables are divided as follows: V(cell1), V(cell2), V(cell3) ... V(cellLast), m(cell1), m(cell2), ... m(cellLast) ... for all 29 parameters
	int idx = blockIdx.x * 256 + threadIdx.x;
	// int idx = threadIdx.x*cells_per_thread;
	//curandState state;
	//curand_init(clock64(), idx, 0, &state);
	//double random = curand_uniform(&state);
	if (idx < num_cells) {
		gCal = gCal_arr[idx]; // get the value of gCal for the current cell from the array
		Pup = Pup_arr[idx]; // get the value of Pup for the current cell from the array
		ACH = ACH_arr[idx]; // get the value of ACH for the current cell from the array

		int simulations = 0;
		int limit = idx + cells_per_thread;
		for (; idx < limit; idx++) {
			vars[(simulations * num_param * num_cells) + idx + (0 * num_cells)] = Vm;
			vars[(simulations * num_param * num_cells) + idx + (1 * num_cells)] = q;
			vars[(simulations * num_param * num_cells) + idx + (2 * num_cells)] = r;
			vars[(simulations * num_param * num_cells) + idx + (3 * num_cells)] = fCMi;
			vars[(simulations * num_param * num_cells) + idx + (4 * num_cells)] = fCMs;
			vars[(simulations * num_param * num_cells) + idx + (5 * num_cells)] = fCQ;
			vars[(simulations * num_param * num_cells) + idx + (6 * num_cells)] = fTC;
			vars[(simulations * num_param * num_cells) + idx + (7 * num_cells)] = fTMC;
			vars[(simulations * num_param * num_cells) + idx + (8 * num_cells)] = fTMM;
			vars[(simulations * num_param * num_cells) + idx + (9 * num_cells)] = Ca_jsr;
			vars[(simulations * num_param * num_cells) + idx + (10 * num_cells)] = Ca_nsr;
			vars[(simulations * num_param * num_cells) + idx + (11 * num_cells)] = Ca_sub;
			vars[(simulations * num_param * num_cells) + idx + (12 * num_cells)] = Cai;
			vars[(simulations * num_param * num_cells) + idx + (13 * num_cells)] = dL;
			vars[(simulations * num_param * num_cells) + idx + (14 * num_cells)] = fCa;
			vars[(simulations * num_param * num_cells) + idx + (15 * num_cells)] = fL;
			vars[(simulations * num_param * num_cells) + idx + (16 * num_cells)] = dT;
			vars[(simulations * num_param * num_cells) + idx + (17 * num_cells)] = fT;
			vars[(simulations * num_param * num_cells) + idx + (18 * num_cells)] = paF;
			vars[(simulations * num_param * num_cells) + idx + (19 * num_cells)] = paS;
			vars[(simulations * num_param * num_cells) + idx + (20 * num_cells)] = pi;
			vars[(simulations * num_param * num_cells) + idx + (21 * num_cells)] = n;
			vars[(simulations * num_param * num_cells) + idx + (22 * num_cells)] = y;
			vars[(simulations * num_param * num_cells) + idx + (23 * num_cells)] = qa;
			vars[(simulations * num_param * num_cells) + idx + (24 * num_cells)] = qi;
			vars[(simulations * num_param * num_cells) + idx + (25 * num_cells)] = I;
			vars[(simulations * num_param * num_cells) + idx + (26 * num_cells)] = O;
			vars[(simulations * num_param * num_cells) + idx + (27 * num_cells)] = R1;
			vars[(simulations * num_param * num_cells) + idx + (28 * num_cells)] = RI;
			vars[(simulations * num_param * num_cells) + idx + (29 * num_cells)] = I_per;
			vars[(simulations * num_param * num_cells) + idx + (30 * num_cells)] = gCal;
			vars[(simulations * num_param * num_cells) + idx + (31 * num_cells)] = Pup;
			vars[(simulations * num_param * num_cells) + idx + (32 * num_cells)] = ACH;
		}
	}
	//__syncthreads();
}

__global__ void computeState(double* x, float* conductances, double* ion_current, int total_cells, double step, int variations, double* x_temp, int num_changing_vars, int cells_per_thread, bool change_noise, bool bar_on, double Iper_ampl, double* ACH_values, double* GcaL_values, double* Pup_values) {
	int idx = blockIdx.x * 256 + threadIdx.x;
	if (idx >= total_cells) {
		return;
	}
	int cell_num;
	int limit = idx + cells_per_thread;
	for (; idx < limit; idx++) {
		cell_num = idx;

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
			kom = 0.06; double ks = 250000.0; double Cao = 2.0; double F = 96485.0; double Ki = 140.0; double Ko = 5.4; double L_cell
			= 70.0; double L_sub = 0.02; double Mgi = 2.5; double Nai = 10.0; double Nao = 140.0; double R2 = 8314.4; double R_cell
			= 4.0; double T = 310.15; double V_in_part = 0.46; double V_jsr_part = 0.0012; double V_nsr_part = 0.0116;
		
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

		ACH_values[idx] = Ach_C;
		GcaL_values[idx] = g_CaL;
		Pup_values[idx] = P_up;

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
		
		i_CaL = i_CaL * (1 - ICaL_ACh_block); //check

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

		j_up = P_up * (1 - Pup_ACh_block) / (1 + K_up / x[cell_num + Cai_i]); //check

		//double Cai = 0.0001;

		V_cell = 0.001 * M_PI * pow(R_cell, 2.0) * L_cell;
		V_nsr = V_nsr_part * V_cell;
		V_in = V_in_part * V_cell - V_sub;


		j_SRCarel = ks * x[cell_num + O_i] * (x[cell_num + Ca_jsr_i] - x[cell_num + Ca_sub_i]);
		//j_SRCarel += x[cell_num + I_per_i]; OLD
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

		y_infinity = 1 / (1 + exp((x[cell_num + Vm_i] - VIf_half + If_Shift_ACh) / 13.5));  //errror?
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
		ion_current[cell_num] = iion;

		// differential equations
		if (!isinf(x[cell_num + q_i] + step * ((q_infinity - x[cell_num + q_i]) / tau_q)) && !isnan(x[cell_num + q_i] + step * ((q_infinity - x[cell_num + q_i]) / tau_q))) {
			x_temp[cell_num + q_i] = x[cell_num + q_i] + step * ((q_infinity - x[cell_num + q_i]) / tau_q);
		}
		else { x_temp[cell_num + q_i] = x[cell_num + q_i]; }

		if (!isinf(x[cell_num + r_i] + step * ((r_infinity - x[cell_num + r_i]) / tau_r)) && !isnan(x[cell_num + r_i]
			+ step * ((r_infinity - x[cell_num + r_i]) / tau_r))) {
			x_temp[cell_num + r_i] = x[cell_num + r_i] + step * ((r_infinity - x[cell_num + r_i]) / tau_r);
		}
		else { x_temp[cell_num + r_i] = x[cell_num + r_i]; }

		if (!isinf(x[cell_num + fCMi_i] + step * (delta_fCMi)) && !isnan(x[cell_num + fCMi_i] + step * (delta_fCMi))) {
			x_temp[cell_num + fCMi_i] = x[cell_num + fCMi_i] + step * (delta_fCMi);
		}
		else { x_temp[cell_num + fCMi_i] = x[cell_num + fCMi_i]; }

		if (!isinf(x[cell_num + fCMs_i] + step * (delta_fCMs)) && !isnan(x[cell_num + fCMs_i] +
			step * (delta_fCMs))) {
			x_temp[cell_num + fCMs_i] = x[cell_num + fCMs_i] + step * (delta_fCMs);
		}
		else { x_temp[cell_num + fCMs_i] = x[cell_num + fCMs_i]; }

		if (!isinf(x[cell_num + fCQ_i] + step * (delta_fCQ)) && !isnan(x[cell_num + fCQ_i] + step * (delta_fCQ))) {
			x_temp[cell_num + fCQ_i] = x[cell_num + fCQ_i] + step * (delta_fCQ);
		}
		else { x_temp[cell_num + fCQ_i] = x[cell_num + fCQ_i]; }

		if (!isinf(x[cell_num + fTC_i] + step * ((delta_fTC))) && !isnan(x[cell_num + dL_i] + step * ((delta_fTC)))) {
			x_temp[cell_num + fTC_i] = x[cell_num + fTC_i] + step * (delta_fTC);
		}
		else { x_temp[cell_num + fTC_i] = x[cell_num + fTC_i]; }

		if (!isinf(x[cell_num + fTMC_i] + step * (delta_fTMC)) && !isnan(x[cell_num + fTMC_i] +
			step * (delta_fTMC))) {
			x_temp[cell_num + fTMC_i] = x[cell_num + fTMC_i] + step * (delta_fTMC);
		}
		else { x_temp[cell_num + fTMC_i] = x[cell_num + fTMC_i]; }

		if (!isinf(x[cell_num + fTMM_i] + step * (delta_fTMM)) && !isnan(x[cell_num + fTMM_i] +
			step * (delta_fTMM))) {
			x_temp[cell_num + fTMM_i] = x[cell_num + fTMM_i] + step * (delta_fTMM);
		}
		else { x_temp[cell_num + fTMM_i] = x[cell_num + fTMM_i]; }

		if (!isinf(x[cell_num + Ca_jsr_i] + step * (j_tr - (j_SRCarel + CQ_tot * delta_fCQ))) &&
			!isnan(x[cell_num + Ca_jsr_i] + step * (j_tr - (j_SRCarel + CQ_tot * delta_fCQ)))) {
			x_temp[cell_num + Ca_jsr_i] = x[cell_num + Ca_jsr_i] + step * (j_tr - (j_SRCarel + CQ_tot * delta_fCQ));
		}
		else { x_temp[cell_num + Ca_jsr_i] = x[cell_num + Ca_jsr_i]; }

		if (!isinf(x[cell_num + Ca_nsr_i] + step * (j_up - j_tr * V_jsr / V_nsr)) && !isnan(x[cell_num + Ca_nsr_i] + step * (j_up - j_tr * V_jsr / V_nsr))) {
			x_temp[cell_num + Ca_nsr_i] = x[cell_num + Ca_nsr_i] + step * (j_up - j_tr * V_jsr / V_nsr);
		}
		else { x_temp[cell_num + Ca_nsr_i] = x[cell_num + Ca_nsr_i]; }

		if (!isinf(x[cell_num + Ca_sub_i] + step * ((j_SRCarel * V_jsr / V_sub - ((i_CaL + i_CaT + i_b_Ca - 2 * i_NaCa) / (2 * F * V_sub) + j_Ca_dif + CM_tot * delta_fCMs))))
			&& !isnan(x[cell_num + Ca_sub_i] + step * (
				(j_SRCarel * V_jsr / V_sub - ((i_CaL + i_CaT + i_b_Ca - 2 * i_NaCa)
					/ (2 * F * V_sub) + j_Ca_dif + CM_tot * delta_fCMs))))) {
			x_temp[cell_num + Ca_sub_i] = x[cell_num + Ca_sub_i] + step * ((j_SRCarel * V_jsr / V_sub - ((i_CaL + i_CaT + i_b_Ca - 2 * i_NaCa) /
				(2 * F * V_sub) + j_Ca_dif + CM_tot * delta_fCMs)));
		}
		else { x_temp[cell_num + Ca_sub_i] = x[cell_num + Ca_sub_i]; }

		if (!isinf(x[cell_num + Cai_i] + step * ((j_Ca_dif * V_sub - j_up * V_nsr) / V_in - (CM_tot * delta_fCMi + TC_tot * delta_fTC
			+ TMC_tot * delta_fTMC))) && !isnan(x[cell_num + Cai_i] + step * ((j_Ca_dif * V_sub - j_up * V_nsr) / V_in - (CM_tot * delta_fCMi +
				TC_tot * delta_fTC
				+ TMC_tot * delta_fTMC)))) {
			x_temp[cell_num + Cai_i] = x[cell_num + Cai_i] + step * ((j_Ca_dif * V_sub - j_up * V_nsr) / V_in - (CM_tot * delta_fCMi
				+ TC_tot * delta_fTC + TMC_tot * delta_fTMC));
		}
		else { x_temp[cell_num + Cai_i] = x[cell_num + Cai_i]; }
		if (!isinf(x[cell_num + dL_i] + step * ((dL_infinity - x[cell_num + dL_i]) / tau_dL)) && !isnan(
			x[cell_num + dL_i] + step * ((dL_infinity - x[cell_num + dL_i]) / tau_dL))) {
			x_temp[cell_num + dL_i] = x[cell_num + dL_i] + step * ((dL_infinity - x[cell_num + dL_i]) / tau_dL);
		}
		else { x_temp[cell_num + dL_i] = x[cell_num + dL_i]; }

		if (!isinf(x[cell_num + fCa_i] + step * ((fCa_infinity - x[cell_num + fCa_i]) / tau_fCa)) && !isnan(x[cell_num + fCa_i] + step * (
			(fCa_infinity - x[cell_num + fCa_i]) / tau_fCa))) {
			x_temp[cell_num + fCa_i] = x[cell_num + fCa_i] + step * ((fCa_infinity - x[cell_num + fCa_i]) / tau_fCa);
		}
		else { x_temp[cell_num + fCa_i] = x[cell_num + fCa_i]; }

		if (!isinf(x[cell_num + fL_i] + step * ((fL_infinity - x[cell_num + fL_i]) / tau_fL)) && !isnan(x[cell_num + fL_i] + step * (
			(fL_infinity - x[cell_num + fL_i]) / tau_fL))) {
			x_temp[cell_num + fL_i] = x[cell_num + fL_i] + step * ((fL_infinity - x[cell_num + fL_i]) / tau_fL);
		}
		else { x_temp[cell_num + fL_i] = x[cell_num + fL_i]; }

		if (!isinf(x[cell_num + dT_i] + step * ((dT_infinity - x[cell_num + dT_i]) / tau_dT)) && !isnan(x[cell_num + dT_i] + step * (
			(dT_infinity - x[cell_num + dT_i]) / tau_dT))) {
			x_temp[cell_num + dT_i] = x[cell_num + dT_i] + step * ((dT_infinity - x[cell_num + dT_i]) / tau_dT);
		}
		else { x_temp[cell_num + dT_i] = x[cell_num + dT_i]; }

		if (!isinf(x[cell_num + fT_i] + step * ((fT_infinity - x[cell_num + fT_i]) / tau_fT)) && !isnan(x[cell_num + fT_i] + step * (
			(fT_infinity - x[cell_num + fT_i]) / tau_fT))) {
			x_temp[cell_num + fT_i] = x[cell_num + fT_i] + step * ((fT_infinity - x[cell_num + fT_i]) / tau_fT);
		}
		else { x_temp[cell_num + fT_i] = x[cell_num + fT_i]; }

		if (!isinf(x[cell_num + paF_i] + step * ((pa_infinity - x[cell_num + paF_i]) / tau_paF)) && !isnan(x[cell_num + paF_i] + step * (
			(pa_infinity - x[cell_num + paF_i]) / tau_paF))) {
			x_temp[cell_num + paF_i] = x[cell_num + paF_i] + step * ((pa_infinity - x[cell_num + paF_i]) / tau_paF);
		}
		else { x_temp[cell_num + paF_i] = x[cell_num + paF_i]; }

		if (!isinf(x[cell_num + paS_i] + step * ((pa_infinity - x[cell_num + paS_i]) / tau_paS)) && !isnan(x[cell_num + paS_i] + step * (
			(pa_infinity - x[cell_num + paS_i]) / tau_paS))) {
			x_temp[cell_num + paS_i] = x[cell_num + paS_i] + step * ((pa_infinity - x[cell_num + paS_i]) / tau_paS);
		}
		else { x_temp[cell_num + paS_i] = x[cell_num + paS_i]; }

		if (!isinf(x[cell_num + pi_i] + step * ((pi_infinity - x[cell_num + pi_i]) / tau_pi)) && !isnan(x[cell_num + pi_i] + step * (
			(pi_infinity - x[cell_num + pi_i]) / tau_pi))) {
			x_temp[cell_num + pi_i] = x[cell_num + pi_i] + step * ((pi_infinity - x[cell_num + pi_i]) / tau_pi);
		}
		else { x_temp[cell_num + pi_i] = x[cell_num + pi_i]; }

		if (!isinf(x[cell_num + n_i] + step * ((n_infinity - x[cell_num + n_i]) / tau_n)) && !isnan(x[cell_num + n_i] + step * ((n_infinity -
			x[cell_num + n_i]) / tau_n))) {
			x_temp[cell_num + n_i] = x[cell_num + n_i] + step * ((n_infinity - x[cell_num + n_i]) / tau_n);
		}
		else { x_temp[cell_num + n_i] = x[cell_num + n_i]; }
		if (!isinf(x[cell_num + y_i] + step * ((y_infinity - x[cell_num + y_i]) / tau_y)) && !isnan(x[cell_num + y_i] + step * ((y_infinity -
			x[cell_num + y_i]) / tau_y))) {
			x_temp[cell_num + y_i] = x[cell_num + y_i] + step * ((y_infinity - x[cell_num + y_i]) / tau_y);
		}
		else { x_temp[cell_num + y_i] = x[cell_num + y_i]; }

		if (!isinf(x[cell_num + qa_i] + step * ((qa_infinity - x[cell_num + qa_i]) / tau_qa)) && !isnan(
			x[cell_num + qa_i] + step * ((qa_infinity - x[cell_num + qa_i]) / tau_qa))) {
			x_temp[cell_num + qa_i] = x[cell_num + qa_i] + step * ((qa_infinity - x[cell_num + qa_i]) / tau_qa);
		}
		else { x_temp[cell_num + qa_i] = x[cell_num + qa_i]; }

		if (!isinf(x[cell_num + qi_i] + step * ((qi_infinity - x[cell_num + qi_i]) / tau_qi)) && !isnan(
			x[cell_num + qi_i] + step * ((qi_infinity - x[cell_num + qi_i]) / tau_qi))) {
			x_temp[cell_num + qi_i] = x[cell_num + qi_i] + step * ((qi_infinity - x[cell_num + qi_i]) / tau_qi);
		}
		else { x_temp[cell_num + qi_i] = x[cell_num + qi_i]; }

		if (!isinf(x[cell_num + I_i] + step * (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i] - (kom * x[cell_num + I_i] -
			koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i]))) && !isnan(x[cell_num + I_i] + step * (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i]
				- kim * x[cell_num + I_i] - (kom * x[cell_num + I_i] - koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i])))) {
			x_temp[cell_num + I_i] = x[cell_num + I_i] + step * (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i] -
				(kom * x[cell_num + I_i] - koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i]));
		}
		else { x_temp[cell_num + I_i] = x[cell_num + I_i]; }

		if (!isinf(x[cell_num + O_i] + step * (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] -
			kom * x[cell_num + O_i] - (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i]))) && !isnan(x[cell_num + O_i]
				+ step * (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i]
					- kom * x[cell_num + O_i] - (kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i])))) {
			x_temp[cell_num + O_i] = x[cell_num + O_i] + step * (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] - kom * x[cell_num + O_i] -
				(kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + O_i] - kim * x[cell_num + I_i]));
		}

		else { x_temp[cell_num + O_i] = x[cell_num + O_i]; }

		if (!isinf(x[cell_num + R1_i] + step * (
			kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i] - (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] -
				kom * x[cell_num + O_i]))) && !isnan(x[cell_num + R1_i] + step * (kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i] -
					(koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] - kom * x[cell_num + O_i])))) {
			x_temp[cell_num + R1_i] = x[cell_num + R1_i] + step * (
				kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i] - (koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + R1_i] -
					kom * x[cell_num + O_i]));
		}
		else { x_temp[cell_num + R1_i] = x[cell_num + R1_i]; }

		if (!isinf(x[cell_num + RI_i] + step * (kom * x[cell_num + I_i] -
			koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i] - (kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i])
			))
			&& !isnan(x[cell_num + RI_i] + step * (kom * x[cell_num + I_i] -
				koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i] - (kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i])
				))) {
			x_temp[cell_num + RI_i] = x[cell_num + RI_i] + step * (kom * x[cell_num + I_i] - koSRCa * pow(x[cell_num + Ca_sub_i], 2.0) * x[cell_num + RI_i] -
				(kim * x[cell_num + RI_i] - kiSRCa * x[cell_num + Ca_sub_i] * x[cell_num + R1_i]));
		}
		else { x_temp[cell_num + RI_i] = x[cell_num + RI_i]; }

		if (change_noise == true) {
			curandState state;
			curand_init(clock64(), idx, 0, &state);
			double random = curand_uniform(&state);
			x_temp[cell_num + I_per_i] = Iper_ampl * (random - 0.5); //max = Iper_amlp/2 = 25
		}
		else {
			x_temp[cell_num + I_per_i] = x[cell_num + I_per_i];
		}

		x_temp[cell_num + Pup_i] = x[cell_num + Pup_i];
		x_temp[cell_num + GcaL_i] = x[cell_num + GcaL_i];
		x_temp[cell_num + ACH_i] = x[cell_num + ACH_i];
	}
	__syncthreads();
}

__global__ void updateState(double* x, double* x_temp, int num_cells, int cells_per_thread) {
	int i;
	//int idx = blockIdx.x * blockDim.x + threadIdx.x;
	int idx = blockIdx.x * 256 + threadIdx.x;
	if (idx >= num_cells) {
		return;
	}
	int variations = 0;
	int limit = idx + cells_per_thread;
	for (; idx < limit; idx++) {
		for (i = 1; i < 33; i++) {
			x[(variations * 33 * num_cells) + idx + (i * num_cells)] = x_temp[(variations * 33 * num_cells) + idx + (i * num_cells)];
		}
	}
	__syncthreads();
}

__global__ void compute_voltage(double* x, double* Vm, double* Iion, double step, double* randNums, int* adj_matrix, int variations,
	int length, int width, int n_cells, int num_changing_vars, int time, bool highway_on, double stimDur, double stimAmp, int tstim, int
	cells_per_thread, bool s2_analysis, int s2_loc, int rho_input) {
	int num_cells = n_cells;
	int m;
	int n;
	double stim = 0.0;
	double Istim1 = 0.0;
	double Istim2 = 0.0;
	double rad = 4;
	double deltx = 70;
	double rho;
	double Cm = 32;
	int tstim2;
	//int idx = blockIdx.x * blockDim.x + threadIdx.x;
	int idx = blockIdx.x * 256 + threadIdx.x;
	if (idx >= num_cells) {
		return;
	}
	int limit = idx + cells_per_thread;
	for (; idx < limit; idx++) {
		m = (0 * num_cells) + idx;
		n = (0 * num_cells * 33) + idx;
		rho = rho_input; //10000; //1e50;//; //  total resistivity
		//CHANGE THIS
		//if (idx < length || idx >= ((length - 1) * width) || idx % length == 0 || idx % width == width - 1) {
		//	rho = 100;
		//}
		if (s2_analysis) {
			//tstim2 = s2time[0] / step;
		}
		// A zero stimulus interval means that periodic stimulation is disabled.
		// The legacy code evaluated time % 0 here and crashed on the first step.
		if (tstim > 0 && time % tstim <= (stimDur / step)) { Istim1 = stimAmp; }
		else { Istim1 = 0.0; }
		if (s2_analysis) {
			if (time >= tstim2 && time <= (stimDur / step) + tstim2) { Istim2 = -150; }
			else { Istim2 = 0.0; }
		}
		// Cable Model
		if (width == 1) {
			if (idx == 0) {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * ((x[n + 1] - x[n])) -
					(Iion[n] + Istim1) / Cm)) && !isnan((x[n]) + (step) * (
						(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * ((x[n + 1] - x[n])) - (Iion[n] + Istim1) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * ((x[n + 1] - x[n])) -
						(Iion[n] + Istim1) / Cm);
					//V[m] = (x[n]) + (step)*( rad/(2*rho*Cm*deltx*deltx)*(x[n+1]-2*x[n] + x[n+length-1]) - (Iion[n] + Istim1) / Cm ); // loop
				}
				else { Vm[m] = x[n]; }
			}
			else if (idx == num_cells - 1) { //last 
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (-x[n] + x[n - 1])
					- (Iion[n]) / Cm)) && !isnan((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (-x[n] + x[n - 1]) -
						(Iion[n]) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (-x[n] + x[n - 1]) - (Iion[n]) / Cm);
					//V[m] = (x[n]) + (step)*( rad/(2*rho*Cm*deltx*deltx)*(x[n+1-length] - 2*x[n] + x[n-1]) - (Iion[n]) /Cm ); // loop
				}
				else { Vm[m] = x[n]; }
			}
			else if (idx == 1) {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
					(Iion[n] + Istim1) / Cm)) && !isnan((x[n]) + (step) * (
						(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) - (Iion[n] + Istim1) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
						(Iion[n] + Istim1) / Cm);
				}
				else { Vm[m] = x[n]; }
			}
			else if (idx == 2) {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
					(Iion[n] + Istim1) / Cm)) && !isnan((x[n]) + (step) * (
						(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) - (Iion[n] + Istim1) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
						(Iion[n] + Istim1) / Cm);
				}
				else { Vm[m] = x[n]; }
			}
			else if (s2_analysis && s2_loc == idx) {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
					(Iion[n] + Istim2) / Cm)) && !isnan((x[n]) + (step) * (
						(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) - (Iion[n] + Istim2) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
						(Iion[n] + Istim2) / Cm);
				}
				else { Vm[m] = x[n]; }
			}
			else if (s2_analysis && s2_loc + 1 == idx) {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
					(Iion[n] + Istim2) / Cm)) && !isnan((x[n]) + (step) * (
						(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) - (Iion[n] + Istim2) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) - (Iion[n] + Istim2) / Cm);
				}
				else { Vm[m] = x[n]; }
			}
			else if (s2_analysis && s2_loc - 1 == idx) {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
					(Iion[n] + Istim2) / Cm)) && !isnan((x[n]) + (step) * (
						(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) - (Iion[n] + Istim2) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (x[n + 1] - 2 * x[n] + x[n - 1]) -
						(Iion[n] + Istim2) / Cm);
				}
				else { Vm[m] = x[n]; }
			}
			else {
				if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * ((x[n - 1] - x[n]) + (x[n + 1] - x[n]))
					- (Iion[n]) / Cm)) && !isnan((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * ((x[n - 1] - x[n]) +
						(x[n + 1] - x[n])) - (Iion[n]) / Cm))) {
					Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * ((x[n - 1] - x[n]) + (x[n + 1] - x[n])) - (Iion[n]) / Cm);
				}
				else { Vm[m] = x[n]; }
			}
		}
		else { //Tissue Model
			// set which cells will get a stimulus
			if (idx == 0 || idx == 1) { stim = Istim1; }
			if (idx == 2 || idx == 0 + length) { stim = Istim1; }
			if (idx == 1 + length || idx == 2 + length) { stim = Istim1; }
			if (idx == 0 + 2 * length || idx == 1 + 2 * length) { stim = Istim1; }
			if (idx == 2 + 2 * length) { stim = Istim1; }

			double voltage_sum = 0;
			int cell_i = 0;
			bool one_way = false;
			for (int arr_i = idx * num_cells; arr_i < (idx + 1) * num_cells; arr_i++) {
				if (adj_matrix[arr_i] == 1) {
					if (one_way) {
						if (!(cell_i < length || cell_i >= ((length - 1) * width) || cell_i % length == 0 || cell_i % width == width - 1)) {
							if (!(idx < length || idx >= ((length - 1) * width) || idx % length == 0 || idx % width == width - 1)) {
								voltage_sum += (x[cell_i] - x[idx]);
							}
						}
						else {
							voltage_sum += (x[cell_i] - x[idx]);
						}
					}
					else {
						voltage_sum += (x[cell_i] - x[idx]);
					}
				}
				cell_i++;
			}

			if (!isinf((x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (voltage_sum)-
				(Iion[n] + stim) / Cm)) && !isnan((x[n]) + (step) * (
					(1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (voltage_sum)-(Iion[n] + stim) / Cm))) {
				Vm[m] = (x[n]) + (step) * ((1e3 * pow(rad, 2.0) * M_PI / (rho * Cm * deltx)) * (voltage_sum)-
					(Iion[n] + stim) / Cm);
			}
			else { Vm[m] = x[n]; }
		}
	}
	__syncthreads();
}

__global__ void update_voltage(double* x, double* Vm, int total_cells, int cells_per_thread) {
	//int idx = blockIdx.x * blockDim.x + threadIdx.x;
	int idx = blockIdx.x * 256 + threadIdx.x;
	if (idx >= total_cells) {
		return;
	}
	int limit = idx + cells_per_thread;
	for (; idx < limit; idx++) {
		int m = (0 * total_cells) + idx;
		int n = (0 * total_cells * 33) + idx;
		x[n] = Vm[m];
	}
	__syncthreads();
}

bool readValuesFromFile(const std::string& filename, double* arr, int array_size) {
	std::ifstream file(filename);
	if (!file.is_open()) {
		std::cerr << "Could not open file " << filename << std::endl;
		return false;
	}

	std::vector<bool> values_seen(array_size, false);
	std::string line;
	int line_number = 0;
	while (std::getline(file, line)) {
		line_number++;
		std::istringstream s(line);
		std::string field;

		int idx = 0;
		double value = 0.0;

		// Read index
		try {
			if (!std::getline(s, field, ',')) {
				std::cerr << "Missing index in " << filename << " at line " << line_number << std::endl;
				return false;
			}
			size_t consumed = 0;
			idx = std::stoi(field, &consumed);
			if (consumed != field.size()) {
				throw std::invalid_argument("trailing characters in index");
			}

			// Read value
			if (!std::getline(s, field, ',')) {
				std::cerr << "Missing value in " << filename << " at line " << line_number << std::endl;
				return false;
			}
			consumed = 0;
			value = std::stod(field, &consumed);
			if (consumed != field.size()) {
				throw std::invalid_argument("trailing characters in value");
			}
		}
		catch (const std::exception& error) {
			std::cerr << "Invalid value in " << filename << " at line " << line_number << ": " << error.what() << std::endl;
			return false;
		}

		if (idx < 0 || idx >= array_size) {
			std::cerr << "Index " << idx << " in " << filename << " is outside the valid range 0.." << array_size - 1 << std::endl;
			return false;
		}
		if (values_seen[idx]) {
			std::cerr << "Duplicate index " << idx << " in " << filename << std::endl;
			return false;
		}
		if (!std::isfinite(value)) {
			std::cerr << "Non-finite value at index " << idx << " in " << filename << std::endl;
			return false;
		}

		arr[idx] = value;
		values_seen[idx] = true;
	}

	file.close();
	for (int idx = 0; idx < array_size; idx++) {
		if (!values_seen[idx]) {
			std::cerr << "Missing index " << idx << " in " << filename << std::endl;
			return false;
		}
	}
	return true;
}

double positiveEnvironmentValue(const char* variable_name, double default_value) {
	const char* raw_value = std::getenv(variable_name);
	if (raw_value == nullptr || raw_value[0] == '\0') {
		return default_value;
	}

	char* end = nullptr;
	double parsed_value = std::strtod(raw_value, &end);
	if (end == raw_value || *end != '\0' || parsed_value <= 0.0) {
		std::cerr << "Ignoring invalid " << variable_name << "='" << raw_value
			<< "'; using " << default_value << std::endl;
		return default_value;
	}
	return parsed_value;
}

std::string environmentString(const char* variable_name, const char* default_value) {
	const char* raw_value = std::getenv(variable_name);
	return raw_value == nullptr || raw_value[0] == '\0' ? default_value : raw_value;
}


int main(int argc, const char* argv[]) {
	std::string sim_name;
	double P_UP_MIN;
	double P_UP_MAX;
	double G_CAL_MIN;
	double G_CAL_MAX;
	double SEED;
	double ACH;
	double KILL;
	double Iper_ampl;
	int GRID_LENGTH = 45;
	bool change_noise;
	bool change_noise_io;
	bool bar_on;
	std::string FILE_NAME;
	//int SEED_SHUFFLE;
	int RHO = 10000;

	std::cout << "Enter simulation name: ";
	std::cin >> sim_name;
	std::cout << "Enter adjacency matrix to use (or grid): ";
	std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
	std::getline(std::cin, FILE_NAME);
	if (FILE_NAME == "grid") {
		std::cout << "Enter grid length (AxA): ";
		std::cin >> GRID_LENGTH;
	}
	std::cout << "Enter Pup min (mM/s): ";
	std::cin >> P_UP_MIN;
	std::cout << "Enter Pup max (mM/s): ";
	std::cin >> P_UP_MAX;
	std::cout << "Enter GcaL min: ";
	std::cin >> G_CAL_MIN;
	std::cout << "Enter GcaL max: ";
	std::cin >> G_CAL_MAX;
	std::cout << "Enter ACh level: ";
	std::cin >> ACH;
	std::cout << "Enter seed: ";
	std::cin >> SEED;
	//std::cout << "Enter killed cell ratio: ";
	//std::cin >> KILL;
	std::cout << "BAR on (0/1): ";
	std::cin >> bar_on;
	std::cout << "Noise on (0/1): ";
	std::cin >> change_noise_io;
	std::cout << "Noise level: ";
	std::cin >> Iper_ampl;
	//std::cout << "Enter seed shuffle: ";
	//std::cin >> SEED_SHUFFLE;
	std::cout << "Enter rho (default 10000): ";
	std::cin >> RHO;
	std::string file_name_voltage = "Scenario_" + sim_name + "_Maltsev_GPU_Voltage.txt";
	std::string file_name_times = "Scenario_" + sim_name + "_times.csv";
	std::string file_name_parameters = "Scenario_" + sim_name + "_parameters.csv";

	double P_UP_RANGE = (P_UP_MAX - P_UP_MIN) / 1000.0;
	double G_CAL_RANGE = G_CAL_MAX - G_CAL_MIN;
	double P_UP = ((P_UP_MAX + P_UP_MIN) / 2) / 1000.0;
	double G_CAL = (G_CAL_MAX + G_CAL_MIN) / 2;

	FILE* fV = fopen(file_name_voltage.c_str(), "w");
	FILE* fT = fopen(file_name_times.c_str(), "w");
	FILE* fP = fopen(file_name_parameters.c_str(), "w");
	if (fV == nullptr || fT == nullptr || fP == nullptr) {
		std::cerr << "Could not create output files in the current directory." << std::endl;
		if (fV != nullptr) fclose(fV);
		if (fT != nullptr) fclose(fT);
		if (fP != nullptr) fclose(fP);
		return EXIT_FAILURE;
	}
	double* dev_vars;
	double* dev_ion_currents;
	double* dev_x_temp;
	double* host_Vtemp;
	double* dev_Vtemp;
	int size;
	//Number of Parameters in the Model
	int num_param = 33;
	// Assume only running 1 simulation initially
	int simulations = 1;
	// Time Step Variables
	double step = positiveEnvironmentValue("SAN_GPU_STEP_MS", 0.01);
	double tend = positiveEnvironmentValue("SAN_GPU_DURATION_MS", 10000.0);
	int iterations = std::max(1, static_cast<int>(tend / step));
	double skip_time_value = positiveEnvironmentValue("SAN_GPU_OUTPUT_INTERVAL_MS", 0.5);
	int skip_timept = std::max(1, static_cast<int>(skip_time_value / step)); // skipping time points in voltage array & time array

	int cells_per_thread = 1; // for cell numbers > 500, one thread may need to work on more than one cell
	//Stimulus Variables
	double stimDur = 0.0;
	double stimAmp = 0.0;
	double stimInterval = 0.0;
	int tstim = stimInterval / step;
	// Sensitivity Analysis? Campana line
	int num_changing_vars = 0;
	// S2 Analysis?
	bool s2_analysis = false;
	int num_cells = 0;
	int grid_size = 0;
	int s2_loc = 0;

	//highway on perimeter
	bool highway_on = false;

	int** M;
	//import adjacency matrix
	bool import_mat = (FILE_NAME != "grid");
	int length = 0;
	int width = 0;
	// IMPORT MAT LOADS ANY ADJACENCY MATRIX NETWORK, THE DEFAULT IS A GRID WHICH IS COMPUTED IN THE 'ELSE' PORTION
	if (import_mat) {
		std::ifstream data(FILE_NAME);
		if (!data.is_open()) {
			std::cerr << "Could not open adjacency matrix " << FILE_NAME << std::endl;
			return EXIT_FAILURE;
		}
		std::string line;
		std::vector<std::vector<std::string> > parsedCsv;
		while (std::getline(data, line))
		{
			std::stringstream lineStream(line);
			std::string cell;
			std::vector<std::string> parsedRow;
			while (std::getline(lineStream, cell, ','))
			{
				parsedRow.push_back(cell);
			}

			parsedCsv.push_back(parsedRow);
		}
		length = parsedCsv.size();
		if (length == 0) {
			std::cerr << "Adjacency matrix is empty: " << FILE_NAME << std::endl;
			return EXIT_FAILURE;
		}
		for (int row = 0; row < length; row++) {
			if (parsedCsv[row].size() != static_cast<size_t>(length)) {
				std::cerr << "Adjacency matrix must be square; row " << row
					<< " has " << parsedCsv[row].size() << " entries, expected " << length << std::endl;
				return EXIT_FAILURE;
			}
		}
		num_cells = length;
		grid_size = (num_cells + 256 - 1) / 256;
		int n = num_cells;
		M = new int* [n];
		for (int j = 0; j < n; j++) {
			M[j] = new int[n];
			for (int k = 0; k < n; k++) {
				try {
					size_t consumed = 0;
					int edge = std::stoi(parsedCsv[j][k], &consumed);
					if (consumed != parsedCsv[j][k].size() || (edge != 0 && edge != 1)) {
						throw std::invalid_argument("expected 0 or 1");
					}
					M[j][k] = edge;
				}
				catch (const std::exception& error) {
					std::cerr << "Invalid adjacency value at row " << j << ", column " << k
						<< ": " << error.what() << std::endl;
					return EXIT_FAILURE;
				}
			}
		}
	}
	else {
		//GRID IS COMPUTED HERE BY DEFAULT WHEN IMPORT MAT IS FALSE
		length = GRID_LENGTH;
		width = GRID_LENGTH;
		num_cells = length * width;
		grid_size = (num_cells + 256 - 1) / 256;
		int rows = length;
		int cols = width;
		int n = rows * cols;
		M = new int* [n];
		for (int j = 0; j < n; j++) {
			M[j] = new int[n];
			for (int k = 0; k < n; k++) {
				M[j][k] = 0;
			}
		}
		for (int r = 0; r < rows; r++) {
			for (int c = 0; c < cols; c++) {
				int i = r * cols + c;
				if (c > 0) {
					M[(i - 1)][i] = 1;
					M[i][(i - 1)] = 1;
				}
				if (r > 0) {
					M[(i - cols)][i] = 1;
					M[i][(i - cols)] = 1;
				}
			}
		}
	}

	bool KILL_CELLS = false;
	if (KILL_CELLS) {
		KILL = 0.4;
		std::vector<int> cells_to_kill;
		int num_to_kill = int(num_cells * KILL);
		int n_chosen = 0;
		while (n_chosen < num_to_kill) {
			int cell_idx = (int)(rand() % num_cells);
			if (!std::count(cells_to_kill.begin(), cells_to_kill.end(), cell_idx)) {
				cells_to_kill.push_back(cell_idx);
				n_chosen++;
			}
		}
		for (int i = 0; i < cells_to_kill.size(); i++) {
			int cell_idx = cells_to_kill[i];
			for (int x = 0; x < num_cells; x++) {
				M[x][cell_idx] = 0;
				M[cell_idx][x] = 0;
			}
		}
	}

	int* dev_graph_adj_matrix;
	dev_graph_adj_matrix = (int*)malloc(num_cells * num_cells * sizeof(int));
	for (int j = 0; j < num_cells; j++) {
		for (int k = 0; k < num_cells; k++) {
			dev_graph_adj_matrix[j + k * num_cells] = M[j][k];
		}
	}
	bool print_adj_matrix = false;
	if (print_adj_matrix) {
		for (int j = 0; j < num_cells; j++) {
			std::cout << "[";
			for (int k = 0; k < num_cells; k++) {
				std::cout << dev_graph_adj_matrix[j + num_cells * k] << ",";
			}
			std::cout << "]" << std::endl;
		}
	}
	int* host_graph_adj_matrix;
	CUDA_CHECK_OR_RETURN(cudaMalloc(&host_graph_adj_matrix, sizeof(int) * num_cells * num_cells));
	CUDA_CHECK_OR_RETURN(cudaMemcpy(host_graph_adj_matrix, dev_graph_adj_matrix, num_cells * num_cells * sizeof(int), cudaMemcpyHostToDevice));

	// The conductance-array path is disabled in computeState; the active model
	// uses the constants declared in that kernel.
	float* conductances = nullptr;

	//NEW
	bool stoichastic_resonance = false;
	if (stoichastic_resonance) {
		//  for a scale bar 100 mkM/L/ms
		// ISRrel = 2*F*jSRCarel*VjSR = 2*96485.3365 C/mol * 100 mkM/L/ms *0.004222301 pL =
		// 2*96485.3365 C/mol * 0.1 mM/L/ms *0.004222301 pL = 81.4780265579 pA
		// Iper_ampl = Iper_ampl / 0.814780265579; // flux in mkM/L/ms
		// Iper_ampl = Iper_ampl / 1000; // flux in mM/L/ms as in the equation here for Jrel
	}

	double* dev_randNums;
	dev_randNums = (double*)malloc(num_cells * sizeof(double));
	srand(SEED);
	for (int i = 0; i < num_cells; i++) {
		dev_randNums[i] = (double)rand() / RAND_MAX;
		if (highway_on) {
			if (i < length || i >= ((length - 1) * width) || i % length == 0 || i % width == width - 1) {
				dev_randNums[i] = 1.0;
			}
		}
	}
	double* host_randNums;
	CUDA_CHECK_OR_RETURN(cudaMalloc(&host_randNums, sizeof(double) * num_cells));
	CUDA_CHECK_OR_RETURN(cudaMemcpy(host_randNums, dev_randNums, num_cells * sizeof(double), cudaMemcpyHostToDevice));

	/* 3/20/2022 SHUFFLE CAUSES BUG WITH XUTILITIES ON VICTORS COMPUTER
	bool shuffle = SEED_SHUFFLE;
	if (shuffle) {
		int n = num_cells;
		std::vector<double> vector_random_nums;
		for (int i = 0; i < n; i++) {
			vector_random_nums.push_back(dev_randNums[i]);
		}
		std::sort(vector_random_nums.begin(), vector_random_nums.end(), std::greater<double>());
		std::shuffle(vector_random_nums.begin(), vector_random_nums.end(), SEED_SHUFFLE);
		for (int i = 0; i < n; i++) {
			dev_randNums[i] = vector_random_nums[i];
		}
	}
	*/

	size = (simulations * num_param * num_cells) + num_cells + (num_param * num_cells);

	// vars array contains voltage&state vartiables for all cells across all simulations
	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_vars, sizeof(double)* size));

	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_ion_currents, sizeof(double)* size));

	double* host_gCal_arr = new double[num_cells];
	double* host_Pup_arr = new double[num_cells];
	double* host_ACH_arr = new double[num_cells];


	for (int i = 0; i < num_cells; i++) {
		host_gCal_arr[i] = -1;
		host_Pup_arr[i] = -1;
		host_ACH_arr[i] = -1;
	}

	bool scan = false;
	if (scan) {
		for (int idx = 0; idx < num_cells; idx++) {
			double G_step = 0.0025;
			double P_step = 0.2 / 1000;
			int orig_x = 98; // originally 97 but added 1 to account for 12 extra sims in 77x77 grid
			double G_start = 0.28;

			// Convert the index into x and y coordinates for the original grid
			int x = idx % orig_x;
			int y = static_cast<int>(floor(static_cast<double>(idx) / orig_x));

			// Calculate the P and G values based on the original grid coordinates
			double P_up = y * P_step;
			double G_CaL = G_start + x * G_step;

			host_Pup_arr[idx] = P_up;
			host_gCal_arr[idx] = G_CaL;
			host_ACH_arr[idx] = 0.1;

			//printf("Cell %d: Pup - %f, GcaL - %f\n", idx + 1, P_up, G_CaL);
			//fprintf(fP, "%d,%f,%f\n", idx + 1, P_up, G_CaL);
		}
	}

	bool uniform_random_dist = false;
	if (uniform_random_dist) {
		for (int idx = 0; idx < num_cells; idx++) {
			double P_up = (P_UP + (dev_randNums[idx] * P_UP_RANGE - double(P_UP_RANGE / 2)));
			double G_CaL = (G_CAL + (dev_randNums[idx] * G_CAL_RANGE - double(G_CAL_RANGE / 2)));
			host_Pup_arr[idx] = P_up;
			host_gCal_arr[idx] = G_CaL;
			host_gCal_arr[idx] = ACH;
			printf("Cell %d: Pup - %f, GcaL - %f\n", idx + 1, P_up, G_CaL);
			fprintf(fP, "%d,%f,%f\n", idx + 1, P_up, G_CaL);
		}
	}

	if (uniform_random_dist) {
		for (int idx = 0; idx < num_cells; idx++) {
			double P_up = (P_UP + (dev_randNums[idx] * P_UP_RANGE - double(P_UP_RANGE / 2)));
			double G_CaL = (G_CAL + (dev_randNums[idx] * G_CAL_RANGE - double(G_CAL_RANGE / 2)));
			printf("Cell %d: Pup - %f, GcaL - %f\n", idx + 1, P_up, G_CaL);
			fprintf(fP, "%d,%f,%f\n", idx + 1, P_up, G_CaL);
		}
	}

	bool clusterize = false;
	if (clusterize) {
		int n = num_cells;
		std::vector<double> vector_random_nums;
		for (int i = 0; i < n; i++) {
			vector_random_nums.push_back(dev_randNums[i]);
		}
		std::sort(vector_random_nums.begin(), vector_random_nums.end(), std::greater<double>());

		int x, y, dx, dy;
		x = y = dx = 0;
		dy = -1;
		int idx_copy = 0;
		int X = int(sqrt(num_cells));
		int Y = int(sqrt(num_cells));
		int t = std::max(X, Y);
		int maxI = t * t;
		for (int i = 0; i < maxI; i++) {
			if ((-X / 2 <= x) && (x <= X / 2) && (-Y / 2 <= y) && (y <= Y / 2)) {
				dev_randNums[int(sqrt(num_cells)) * (x + int(int(sqrt(num_cells)) / 2)) + (y + int(int(sqrt(num_cells)) / 2))] = vector_random_nums[idx_copy];
				idx_copy++;
			}
			if ((x == y) || ((x < 0) && (x == -y)) || ((x > 0) && (x == 1 - y))) {
				t = dx;
				dx = -dy;
				dy = t;
			}
			x += dx;
			y += dy;
		}
	}

	bool clusterize_method2 = false;
	if (clusterize_method2) {
		int n = num_cells;
		std::vector<double> vector_random_nums;
		for (int i = 0; i < n; i++) {
			vector_random_nums.push_back(dev_randNums[i]);
		}
		std::sort(vector_random_nums.begin(), vector_random_nums.end(), [](const double& v1, const double& v2) {
			return (abs(v1 - 0.5) < abs(v2 - 0.5));
			});

		int x, y, dx, dy;
		x = y = dx = 0;
		dy = -1;
		int idx_copy = 0;
		int X = int(sqrt(num_cells));
		int Y = int(sqrt(num_cells));
		int t = std::max(X, Y);
		int maxI = t * t;
		for (int i = 0; i < maxI; i++) {
			if ((-X / 2 <= x) && (x <= X / 2) && (-Y / 2 <= y) && (y <= Y / 2)) {
				dev_randNums[int(sqrt(num_cells)) * (x + int(int(sqrt(num_cells)) / 2)) + (y + int(int(sqrt(num_cells)) / 2))] = vector_random_nums[idx_copy];
				idx_copy++;
			}
			if ((x == y) || ((x < 0) && (x == -y)) || ((x > 0) && (x == 1 - y))) {
				t = dx;
				dx = -dy;
				dy = t;
			}
			x += dx;
			y += dy;
		}
	}

	// Read values from the CSV files
	bool read_file = true;
	if (read_file) {
		std::string gcal_file = environmentString("SAN_GPU_GCAL_FILE", "gCal_init.csv");
		std::string pup_file = environmentString("SAN_GPU_PUP_FILE", "Pup_init.csv");
		std::string ach_file = environmentString("SAN_GPU_ACH_FILE", "ACH_init.csv");
		if (!readValuesFromFile(gcal_file, host_gCal_arr, num_cells)
			|| !readValuesFromFile(pup_file, host_Pup_arr, num_cells)
			|| !readValuesFromFile(ach_file, host_ACH_arr, num_cells)) {
			std::cerr << "Initial-condition files must contain exactly one indexed value for every simulated cell." << std::endl;
			return EXIT_FAILURE;
		}
		for (int i = 0; i < num_cells; i++) {
			host_Pup_arr[i] /= 1000;
		}
	}

	bool homogeneous_network = false;
	if (homogeneous_network) {
		// Initialize the arrays
		for (int i = 0; i < num_cells; i++) {
			host_gCal_arr[i] = 0.46;
			host_Pup_arr[i] = 0.012;
			host_ACH_arr[i] = 0.1;
		}
	}

	// Check for negative values
	for (int i = 0; i < num_cells; i++) {
		if (host_gCal_arr[i] < 0 || host_Pup_arr[i] < 0 || host_ACH_arr[i] < 0) {
			printf("less than 0 found!\n");
			break;
		}
	}

	// Assume that these arrays are already initialized with values on the host

	double* dev_gCal_arr;
	double* dev_Pup_arr;
	double* dev_ACH_arr;

	// Allocate memory for the gCal, Pup and ACH arrays on the device
	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_gCal_arr, num_cells * sizeof(double)));
	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_Pup_arr, num_cells * sizeof(double)));
	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_ACH_arr, num_cells * sizeof(double)));

	// Copy the arrays from host to device
	CUDA_CHECK_OR_RETURN(cudaMemcpy(dev_gCal_arr, host_gCal_arr, num_cells * sizeof(double), cudaMemcpyHostToDevice));
	CUDA_CHECK_OR_RETURN(cudaMemcpy(dev_Pup_arr, host_Pup_arr, num_cells * sizeof(double), cudaMemcpyHostToDevice));
	CUDA_CHECK_OR_RETURN(cudaMemcpy(dev_ACH_arr, host_ACH_arr, num_cells * sizeof(double), cudaMemcpyHostToDevice));
	// Call the kernel function
	initialConditions << <grid_size, 256 >> > (dev_vars, num_param, num_cells, cells_per_thread, dev_gCal_arr, dev_Pup_arr, dev_ACH_arr);
	CUDA_CHECK_OR_RETURN(cudaGetLastError());

	// results of the computeState kernel cudaMalloc( &dev ion currents, sizeof(double)*num cells*simulations);
	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_x_temp, sizeof(double)* size));

	// result of the computeVoltage kernel
	host_Vtemp = (double*)malloc(sizeof(double) * num_cells * simulations);
	CUDA_CHECK_OR_RETURN(cudaMalloc(&dev_Vtemp, sizeof(double)* num_cells* simulations));

	//count how many time ticks to reach 4ms -victor5ms
	printf("\nRUNNING SIMULATION\n");

	//VICTOR GEFORCE GTX TITAN IS COMPUTE CAPBILITY 3.5 AND THIS MUST BE SPECIFIED IN NVCC COMPILER
	//https://stackoverflow.com/questions/55538036/cuda-nvcc-no-kernel-image-is-available-for-execution-on-the-device-what-is

	fprintf(fP, "Rho,%d\n", RHO);
	fprintf(fP, "Seed,%f\n", SEED);
	fprintf(fP, "Num_cells,%d\n", num_cells);
	fprintf(fP, "Tend,%f\n", tend);
	fprintf(fP, "Step,%f\n", step);
	fprintf(fP, "Skip time value,%f\n", skip_time_value);
	fprintf(fP, "P_up_min,%f\n", P_UP_MIN);
	fprintf(fP, "P_up_max,%f\n", P_UP_MAX);
	fprintf(fP, "G_cal_min,%f\n", G_CAL_MIN);
	fprintf(fP, "G_cal_max,%f\n", G_CAL_MAX);
	fprintf(fP, "cell_num,Pup,GcaL,ACH\n");
	fprintf(fT, "time_ms\n");

	double* d_ACH_values, * d_GcaL_values, * d_Pup_values;
	double* h_ACH_values, * h_GcaL_values, * h_Pup_values;

	// Allocate device memory
	CUDA_CHECK_OR_RETURN(cudaMalloc((void**)&d_ACH_values, num_cells * sizeof(double)));
	CUDA_CHECK_OR_RETURN(cudaMalloc((void**)&d_GcaL_values, num_cells * sizeof(double)));
	CUDA_CHECK_OR_RETURN(cudaMalloc((void**)&d_Pup_values, num_cells * sizeof(double)));

	// Allocate host memory
	h_ACH_values = (double*)malloc(num_cells * sizeof(double));
	h_GcaL_values = (double*)malloc(num_cells * sizeof(double));
	h_Pup_values = (double*)malloc(num_cells * sizeof(double));

	int trigger_change_noise_ts = std::max(1, static_cast<int>(4.0 / step));
	bool print = true;
	int time = 0;
	while (time < iterations) {
		if (time % trigger_change_noise_ts == 0) {
			change_noise = change_noise_io;
		}

		computeState << <grid_size, 256 >> > (dev_vars, conductances, dev_ion_currents, num_cells,
			step, simulations, dev_x_temp, num_changing_vars, cells_per_thread, change_noise, bar_on, Iper_ampl, d_ACH_values, d_GcaL_values, d_Pup_values);		

		updateState << <grid_size, 256 >> > (dev_vars, dev_x_temp, num_cells, cells_per_thread); //WORKS

		compute_voltage << <grid_size, 256 >> > (dev_vars, dev_Vtemp,
			dev_ion_currents, step, host_randNums, host_graph_adj_matrix, simulations, int(sqrt(num_cells)), int(sqrt(num_cells)), num_cells, num_changing_vars, time, highway_on, stimDur, stimAmp,
			tstim, cells_per_thread, s2_analysis, s2_loc, RHO);

		update_voltage << <grid_size, 256 >> > (dev_vars, dev_Vtemp,  //WORKS
			num_cells, cells_per_thread);
		CUDA_CHECK_OR_RETURN(cudaGetLastError());

		if (change_noise == true) {
			change_noise = false;
		}
		//err = cudaMemcpy(host_vars, dev_vars, size * sizeof(double), cudaMemcpyDeviceToHost);

		//update Voltage and time arrays and write data to file
		if (time % skip_timept == 0) {

			// Print the results
			if (print) {
				// Copy the results back to the host
				CUDA_CHECK_OR_RETURN(cudaMemcpy(h_ACH_values, d_ACH_values, num_cells * sizeof(double), cudaMemcpyDeviceToHost));
				CUDA_CHECK_OR_RETURN(cudaMemcpy(h_GcaL_values, d_GcaL_values, num_cells * sizeof(double), cudaMemcpyDeviceToHost));
				CUDA_CHECK_OR_RETURN(cudaMemcpy(h_Pup_values, d_Pup_values, num_cells * sizeof(double), cudaMemcpyDeviceToHost));
				for (int i = 0; i < num_cells; i++) {
					fprintf(fP, "%d,%f,%f,%f\n", i + 1, h_Pup_values[i], h_GcaL_values[i], h_ACH_values[i]);
				}
				printf("Recorded effective Pup, GcaL, and ACh values for %d cells.\n", num_cells);
				print = false;
			}

			CUDA_CHECK_OR_RETURN(cudaMemcpy(host_Vtemp, dev_Vtemp, num_cells * simulations * sizeof(double), cudaMemcpyDeviceToHost));
			for (int i = 0; i < num_cells * simulations; i++) {
				fprintf(fV, "%f ", host_Vtemp[i]);
			}
			fprintf(fV, "\n");
			fprintf(fT, "%.10g\n", time * step);
			printf("Time: %f \n", time * step);
		}
		time++;
	}
	CUDA_CHECK_OR_RETURN(cudaDeviceSynchronize());
	// The voltage matrix can be opened in MATLAB with dlmread.
	/* The model computations are finished. This last section only writes data to files and
	cleaning up the memory*/
	fclose(fV);
	fclose(fT);
	fclose(fP);
	//cudaEventRecord(stop, 0);
	//cudaEventSynchronize(stop);
	//cudaEventElapsedTime(&elapsedTime, start, stop);

	// Free device and host memory
	cudaFree(d_ACH_values);
	cudaFree(d_GcaL_values);
	cudaFree(d_Pup_values);

	free(h_ACH_values);
	free(h_GcaL_values);
	free(h_Pup_values);

	cudaFree(dev_vars);
	cudaFree(dev_ion_currents);
	cudaFree(dev_x_temp);
	free(host_Vtemp);
	cudaFree(dev_Vtemp);
	cudaFree(dev_gCal_arr);
	cudaFree(dev_Pup_arr);
	cudaFree(dev_ACH_arr);
	cudaFree(host_graph_adj_matrix);
	cudaFree(host_randNums);
	free(dev_graph_adj_matrix);
	free(dev_randNums);
	delete[] host_gCal_arr;
	delete[] host_Pup_arr;
	delete[] host_ACH_arr;
	for (int row = 0; row < num_cells; row++) {
		delete[] M[row];
	}
	delete[] M;

	//printf("Elapsed_Time = %f s \n", elapsedTime / 1000);
	printf("\n");
	printf("Calculating Simulation outputs...\n");
	printf("\n");

	printf("Program is Done\n");
}
