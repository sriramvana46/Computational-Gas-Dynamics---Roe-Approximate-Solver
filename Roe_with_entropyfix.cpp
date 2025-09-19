#include<iostream>
#include<cmath>
#include<iomanip>
#include<fstream>
#define epsilon 1e-06
using namespace std;


void initial_cond(double rho[400], double P[400], double u[400])
{
    for(int i = 0; i<200; i++)
    {
        rho[i] = 1.0;
        rho[200+i] = 0.125;
        P[i] = 1.0;
        P[200+i] = 0.1;
        u[i] = 0.0;
        u[200+i] = 0.0;
    }
}


void Calculate_H(double gamma, double H[400], double P[400], double rho[400], double u[400])
{
    for(int i = 0; i < 400; i++)
    {
        H[i] = (pow(u[i],2)/2) + gamma*P[i]/(rho[i]*(gamma - 1));
    }
}


void initial_conditions_for_U(double gamma, double U1[400], double U2[400], double U3[400],double rho[400], double P[400], double u[400])
{
    for(int i = 0; i < 400; i++)
    {
        U1[i] = rho[i];
        U2[i] = rho[i]*u[i];
        U3[i] = 0.5*(rho[i]*pow(u[i],2)) + P[i]/(gamma - 1.0);
    }
}


void calculate_tilde_values(double gamma, double ut[401], double Ht[401], double at[401], double rho[400], double u[400], double H[400])
{
    ut[0] = u[0];
    Ht[0] = H[0];
    at[0] = (gamma - 1.0)*(Ht[0] - pow(ut[0],2)*0.5);
    for(int i = 1; i < 400; i++)
    {
        ut[i] = (pow(rho[i],0.5)*u[i] + pow(rho[i-1],0.5)*u[i-1])/(pow(rho[i],0.5) + pow(rho[i-1],0.5));
        Ht[i] = (pow(rho[i],0.5)*H[i] + pow(rho[i-1],0.5)*H[i-1])/(pow(rho[i],0.5) + pow(rho[i-1],0.5));
        at[i] = pow((gamma - 1.0)*(Ht[i] - (pow(ut[i],2)*0.5)),0.5);
    }
    ut[400] = u[399];
    Ht[400] = H[399];
    at[400] = (gamma - 1.0)*(Ht[400] - pow(ut[400],2)*0.5);

}

void calculate_lamda_tilde(double Lt1[401], double Lt2[401], double Lt3[401], double ut[401], double at[401])
{
    for(int i = 0; i < 401; i++)
    {
        Lt1[i] = ut[i] - at[i];
        Lt2[i] = ut[i];
        Lt3[i] = ut[i] + at[i];
    }
}

void eigen_vectors(double K11[401], double K12[401], double K13[401], double K21[401], double K22[401], double K23[401], double K31[401], double K32[401], double K33[401], double ut[401], double at[401], double Ht[401])
{
    for(int i = 0; i < 401; i++)
    {
        K11[i] = 1.0;
        K12[i] = ut[i] - at[i];
        K13[i] = Ht[i] - at[i]*ut[i];
        K21[i] = 1.0;
        K22[i] = ut[i];
        K23[i] = pow(ut[i],2)*0.5;
        K31[i] = 1.0;
        K32[i] = ut[i] + at[i];
        K33[i] = Ht[i] + at[i]*ut[i];
    }
}

void calculate_del_tilde_values(double gamma, double delt1[401], double delt2[401], double delt3[401], double U1[400], double U2[400], double U3[400], double Ht[401], double ut[401], double at[401])
{
    delt2[0] = 0.0;
    delt1[0] = 0.0;
    delt3[0] = 0.0;
    for(int i = 1; i < 400; i++)
    {
        delt2[i] = ((gamma - 1.0)/pow(at[i],2))*((U1[i] - U1[i-1])*(Ht[i] - pow(ut[i],2)) + ut[i]*(U2[i] - U2[i-1]) - (U3[i] - U3[i-1]));
        delt1[i] = (1/(2.0*at[i]))*((U1[i] - U1[i-1])*(ut[i] + at[i]) - (U2[i] - U2[i-1]) - at[i]*delt2[i]);
        delt3[i] = (U1[i] - U1[i-1]) - delt1[i] - delt2[i];
    }
    delt2[400] = 0.0;
    delt1[400] = 0.0;
    delt3[400] = 0.0;
}

void calculate_flux_at_cell_centres(double gamma, double F1[400], double F2[400], double F3[400], double rho[400], double u[400], double P[400])
{
    for(int i=0; i<400; i++)
    {
        F1[i] = rho[i]*u[i];
        F2[i] = rho[i]*pow(u[i],2) + P[i];
        F3[i] = u[i]*((rho[i]*0.5*pow(u[i],2)) + (P[i]/(gamma - 1.0)) + P[i]);
    }
}

void calculate_flux_at_faces(double f1[401], double f2[401], double f3[401], double F1[400], double F2[400], double F3[400], double Lt1[401], double Lt2[401], double Lt3[401], double delt1[401], double delt2[401], double delt3[401], double K11[401], double K12[401], double K13[401], double K21[401], double K22[401], double K23[401], double K31[401], double K32[401], double K33[401])
{
    f1[0] = F1[0];
    f2[0] = F2[0]; 
    f3[0] = F3[0]; 
    for(int i = 1; i < 400; i++)
    {
        f1[i] = 0.5*(F1[i] + F1[i-1]) - 0.5*(fabs(Lt1[i])*delt1[i]*K11[i] + fabs(Lt2[i])*delt2[i]*K21[i] + fabs(Lt3[i])*delt3[i]*K31[i]);
        f2[i] = 0.5*(F2[i] + F2[i-1]) - 0.5*(fabs(Lt1[i])*delt1[i]*K12[i] + fabs(Lt2[i])*delt2[i]*K22[i] + fabs(Lt3[i])*delt3[i]*K32[i]);
        f3[i] = 0.5*(F3[i] + F3[i-1]) - 0.5*(fabs(Lt1[i])*delt1[i]*K13[i] + fabs(Lt2[i])*delt2[i]*K23[i] + fabs(Lt3[i])*delt3[i]*K33[i]);
    }
    f1[400] = F1[399]; 
    f2[400] = F2[399]; 
    f3[400] = F3[399]; 
}

void calculate_U(double dt, double dx, double U1[400], double U2[400], double U3[400], double f1[400], double f2[400], double f3[400])
{
    for(int i = 0; i < 400; i++)
    {
        U1[i] = U1[i] - (dt/dx)*(f1[i+1] - f1[i]);
        U2[i] = U2[i] - (dt/dx)*(f2[i+1] - f2[i]);
        U3[i] = U3[i] - (dt/dx)*(f3[i+1] - f3[i]);
    }
}

void calculate_P_rho_u_e(double gamma, double P[400], double rho[400], double e[400], double u[400], double U1[400], double U2[400], double U3[400])
{
    double gamma_m1 = gamma - 1.0;
    for(int i = 0; i < 400; i++)
    {
        rho[i] = U1[i];
        u[i] = U2[i]/U1[i];
        e[i] = U3[i]/U1[i];
        P[i] = (U3[i] - 0.5*(pow(U2[i],2)/U1[i]))*(gamma - 1);
    }
}


double calculate_max_lamda(double u[400], double a[400])
{
    double max_value = 0.0;
    for(int i = 0; i < 400; i++)
    {
        double lam1_abs = fabs(u[i] - a[i]);
        double lam2_abs = fabs(u[i]);
        double lam3_abs = fabs(u[i] + a[i]);

        double current_max = lam1_abs;
        if (lam2_abs > current_max) current_max = lam2_abs;
        if (lam3_abs > current_max) current_max = lam3_abs;

        if (current_max > max_value) max_value = current_max;
    }
    return max_value; 
}

void update_lamda_tilde_values(double Lt1[401], double Lt2[401], double Lt3[401])
{
    for(int i = 0; i < 401; i++)
    {
        if (fabs(Lt1[i]) > epsilon)
        {
            Lt1[i] = Lt1[i];            
        }
        else
        {
            Lt1[i] = 0.5*((pow(Lt1[i],2)/epsilon) + epsilon);        
        }
        if (fabs(Lt3[i]) > epsilon)
        {
            Lt3[i] = Lt3[i];
        }
        else
        {
            Lt3[i] = 0.5*((pow(Lt3[i],2)/epsilon) + epsilon); 
        }   
    }
}


int main()
{
    double rho[400], P[400], u[400], H[400], e[400];
    double U1[400], U2[400], U3[400];
    double ut[401], Ht[401], at[401];
    double Lt1[401], Lt2[401], Lt3[401];
    double K11[401], K12[401], K13[401], K21[401], K22[401], K23[401], K31[401], K32[401], K33[401];
    double delt1[401], delt2[401], delt3[401];
    double F1[400], F2[400], F3[400];
    double f1[401], f2[401], f3[401];
    double gamma = 1.4;
    const int N_cells = 400;
    const double L_domain = 1.0;
    const double dx = L_domain / N_cells;
    double sim_time = 0.15;
    double lamda_max;
    double CFL = 0.8; 
    double dt;
    double t = 0.0;

    initial_cond(rho, P, u);
    initial_conditions_for_U(gamma, U1, U2, U3, rho, P, u);
    ofstream outfile("Roe_Approx_Results.txt");

    do
    {
        Calculate_H(gamma, H, P, rho, u);
        calculate_tilde_values(gamma, ut, Ht, at, rho, u, H);
        lamda_max = calculate_max_lamda(ut, at);
        dt = CFL * dx / lamda_max;
        calculate_lamda_tilde(Lt1, Lt2, Lt3, ut, at);
        update_lamda_tilde_values(Lt1, Lt2, Lt3);
        eigen_vectors(K11, K12, K13, K21, K22, K23, K31, K32, K33, ut, at, Ht);
        calculate_del_tilde_values(gamma, delt1, delt2, delt3, U1, U2, U3, Ht, ut, at);
        calculate_flux_at_cell_centres(gamma, F1, F2, F3, rho, u, P);
        calculate_flux_at_faces(f1, f2, f3, F1, F2, F3, Lt1, Lt2, Lt3, delt1, delt2, delt3, K11, K12, K13, K21, K22, K23, K31, K32, K33);
        calculate_U(dt, dx, U1, U2, U3, f1, f2, f3);
        calculate_P_rho_u_e(gamma, P, rho, e, u, U1, U2, U3);
        t = t + dt;

    } while (t <=sim_time);

    outfile << fixed << setprecision(8);
    outfile << "x\t\t\trho\t\t\tu\t\t\tP\t\t\te" << endl;
    for(int i = 0; i < N_cells; i++)
    {
        double x = (i + 0.5) * dx;
        outfile << x << "\t\t" << rho[i] << "\t\t" << u[i] << "\t\t" << P[i] << "\t\t" << e[i] << endl;
    }
    outfile.close();
    cout << "Simulation finished at t = " << t-dt << endl;
    cout << "Results printed in Roe_Approx_Results.txt" << endl;

    return 0;
    

}