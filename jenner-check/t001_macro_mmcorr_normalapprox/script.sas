/**MACRO CODE**/
%macro MMCorr_NormalApprox(data=,ID=,rep=,var1=,var2=);
/*Convert to long format*/
data &data._long (drop=&var1. &var2. i); *univariate format;
	set &data. (keep=&ID. &rep. &var1. &var2.);

	array var[2] &var1. &var2.;
	do i = 1 to 2;
		Vtype = i;
 		Response = var[i];
		output;
	end;
run;

/*Fit Hamlett (2004) mixed model*/
proc mixed data=&data._long method=ml covtest asycov asycorr;
	class &ID. vtype &rep.;
	model response = vtype / solution ddfm=kr;
	random vtype / type=un subject=&ID. v vcorr;
	repeated vtype / type=un subject=&rep.(&ID.);
	ods output VCorr=VCorr ConvergenceStatus=CS asycorr=asycorr asycov=asycov CovParms=CovParms;
run;

/*Use delta method to find SE(rho) and calculate CI and p-value based on normality*/
proc iml;
	use Covparms;
	read all var {Estimate} into Cov_estimate;
	close Covparms;

	use Asycov;
	read all var {CovP1 CovP2 CovP3 CovP4 CovP5 CovP6} into asycov;
	close Asycov;

	a = Cov_estimate[1];
	b = Cov_estimate[2];
	c = Cov_estimate[3];
	g = Cov_estimate[4];
	h = Cov_estimate[5];
	i = Cov_estimate[6];

	rhohat = (b+h)/sqrt((a+g)*(c+i));

	df_da = -0.5*((b+h)*(c+i))/sqrt(((a+g)*(c+i))**3);
	df_db = 1/sqrt((a+g)*(c+i));
	df_dc = -0.5*(b+h)*(a+g)/sqrt(((a+g)*(c+i))**3);
	df_dg = -0.5*(b+h)*(c+i)/sqrt(((a+g)*(c+i))**3);
	df_dh = 1/sqrt((a+g)*(c+i));
	df_di = -0.5*(b+h)*(a+g)/sqrt(((a+g)*(c+i))**3);

	create partialderiv var {df_da df_db df_dc df_dg df_dh df_di};
	append;
	close partialderiv;

	use partialderiv;
	read all var {df_da df_db df_dc df_dg df_dh df_di} into partialderiv;
	close partialderiv;

	Sigma = asycov;

	rho_var = partialderiv*Sigma*t(partialderiv);
	rho_SE = sqrt(rho_var);

	l95=rhohat-1.96*rho_SE;
	u95=rhohat+1.96*rho_SE;
	p = (1-cdf("normal",abs(rhohat),0,rho_SE))*2;

	NormalApproxOutput = j(1,5,.);
	NormalApproxOutput[,1]=rhohat;
	NormalApproxOutput[,2]=rho_SE;
	NormalApproxOutput[,3]=l95;
	NormalApproxOutput[,4]=u95;
	NormalApproxOutput[,5]=p;
	Outtitle={'Estimate'  'Std Error'  '95% CI Lower Bound'  '95% CI Upper Bound' 'Pvalue'};
	Varnames=t("&var1. and &var2.");

	PRINT NormalApproxOutput[colname=Outtitle rowname=Varnames];

quit;
%mend MMCorr_NormalApprox;

data rm;
 call streaminit(7);
 do id=1 to 15;
  u=rand('normal');
  do visit=1 to 3;
   x=u+rand('normal');
   y=0.6*u+rand('normal');
   output;
  end;
 end;
run;
%MMCorr_NormalApprox(data=rm,ID=id,rep=visit,var1=x,var2=y);
