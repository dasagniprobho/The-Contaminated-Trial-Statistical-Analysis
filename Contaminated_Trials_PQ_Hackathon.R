install.packages(c("mice","car"))
library(mice); library(car)

d <- read.csv("E:\\Official\\Agniprobho_Official\\Courses and Certifications\\hackathon_PowerQuest\\trialx_hackathon_data.csv",
	 stringsAsFactors = TRUE)
d$treatment <- relevel(d$treatment, ref = "Placebo")
d$site      <- factor(d$site)
d$device    <- factor(d$device_flag)
d$delta_sbp <- d$sbp_0 - d$sbp_12          # positive = BP fell
d$drop      <- as.integer(!is.na(d$dropout_week))
sbp <- c("sbp_0","sbp_4","sbp_8","sbp_12")

# 1.1 Data Quality Report

## Missing data: by variable, by site and treatment
colSums(is.na(d[,c("age","bmi",sbp)]))
aggregate(is.na(d[,c("age","bmi",sbp[-1])]),d[,c("site","treatment")],sum)
d$patient_id[!complete.cases(d[,c("age","bmi",sbp)])]

## Outliers: 1.5 x IQR
flag = function(x)
{
	q=quantile(x,c(0.25,0.75),na.rm=TRUE)
	h=1.5*diff(q)
	which(x<q[1]-h | x>q[2]+h)
}

for(v in c(sbp,"delta_sbp","bmi","age"))
{
	cat("\n",v,"\n")
	print(d[flag(d[[v]]),c("patient_id","site",v)])
}

## Distributions
boxplot(delta_sbp~treatment+site,d)
qqnorm(d$delta_sbp)
qqline(d$delta_sbp)
aggregate(delta_sbp~site+treatment,d,function(x)shapiro.test(x)$p.value)

## baseline balance
smd=function(v)
{
	m=tapply(d[[v]],d$treatment, mean,na.rm=TRUE)
	s=tapply(d[[v]],d$treatment,var,na.rm=TRUE)
	unname((m[2]-m[1])/sqrt(mean(s)))
}

sapply(c("age","bmi","sbp_0"),smd)
table(d$sex,d$treatment)

# 1.2 Device Switch
s2 = droplevels(subset(d,site=="2"& !is.na(sbp_12)))
m_dev=lm(sbp_12~sbp_0+treatment+device,s2)
summary(m_dev)
confint(m_dev)

# Assumptions
par(mfrow=c(2,2))
plot(m_dev)
par(mfrow=c(1,1))
shapiro.test(resid(m_dev))
# Levene's test for homogeneity of variance-
# Check whether the spread(variance) of model's residuals differs significantly across the groups
leveneTest(resid(m_dev),s2$device)
anova(m_dev, lm(sbp_12~sbp_0*device+treatment,s2))

# 1.3 Dropout Mechanism

# Visual: retention by treatment and site
ret= sapply(split(d, list(d$treatment,d$site)),
		function(g) colMeans(!is.na(g[sbp])))
matplot(c(0,4,8,12),ret,type="b", pch=1:6,col=1:6,lty=1,
		xlab="Week",ylab="Proportion observed")
legend("bottomleft",colnames(ret),pch=1:6,col=1:6)

# Visual: mean SBP, completers(0) vs dropouts(1)
traj = sapply(split(d[sbp],d$drop),colMeans, na.rm=TRUE)
matplot(c(0,4,8,12), traj, type="b", pch=0:1, col=1:2,
        xlab="Week", ylab="Mean SBP")
legend("topright", c("Completed","Dropped"), pch=0:1, col=1:2)

# Logistic Regression
summary(glm(drop~treatment+site+age+sex+bmi+sbp_0, binomial,d))

# Does the Week 4 change predict Week 8 dropout?
r=subset(d, !is.na(sbp_4))
r$d8 = as.integer(is.na(r$sbp_8))
r$ch4 = r$sbp_0 - r$sbp_4
summary(glm(d8~treatment+site+sbp_0, binomial,r))

table(d$site,d$deviation_flag) # Decision table


# 2.1 model specification
cc= subset(d, !is.na(delta_sbp))
f = delta_sbp~treatment+sbp_0+site+device

# 2.2 Primary test
fit=lm(f,cc)
summary(fit)
confint(fit)
df.residual(fit)
coef(fit)["treatmentTrX"]/sigma(fit)	#effect size

shapiro.test(resid(fit))
leveneTest(resid(fit),cc$treatment)
anova(fit, update(fit, .~.+treatment:sbp_0))

# Dealing with the missing data
imp= mice(d[,c("treatment","site","device",sbp)],
		m=50,seed=123, printFlag=FALSE)
mi = with(imp,lm(I(sbp_0-sbp_12)~treatment+sbp_0+site+device))
summary(pool(mi),conf.int=TRUE)

# 2.3 Site-level tests with Holm
res= t(sapply(split(cc,cc$site), 
	function(g){
		m = lm(delta_sbp~treatment+sbp_0,g)
		c(n=nrow(g),summary(m)$coef["treatmentTrX",],
			confint(m)["treatmentTrX",])
	}))
cbind(res, p_holm =p.adjust(res[,"Pr(>|t|)"],"holm"))

# Treatment and site interaction
anova(lm(delta_sbp~treatment+sbp_0+site,cc),
	lm(delta_sbp~treatment*site+sbp_0,cc))

# 3.1 BMI as effect modifier

cc$bmi_high = factor(cc$bmi>median(d$bmi,na.rm=TRUE),labels=c("Low","High"))
cc$bmi_c = cc$bmi - mean(cc$bmi, na.rm=TRUE)

summary(lm(update(f, .~.+treatment*bmi_high),cc))
summary(lm(update(f, .~.+treatment*bmi_c),cc))

# 3.2 Excluding site 3

no3= lm(f, droplevels(subset(cc,site!="3")))
b1 = coef(fit)["treatmentTrX"]
b2 = coef(no3)["treatmentTrX"]

c(all=unname(b1), no_site3=unname(b2),
	abs_change=unname(b2-b1), pct_change=unname(100*(b2-b1)/b1))
summary(no3)
confint(no3)

for(k in seq(0,10,2))
{
	a=lapply(1:50, function(i){
				x=complete(imp,i)
				w=is.na(d$sbp_12) & d$treatment=="TrX"
				x$sbp_12[w] =  x$sbp_12[w]+k
				lm(I(sbp_0-sbp_12)~treatment+sbp_0+site+device, x)
				})
	print(c(k=k, summary(pool(as.mira(a)))[2,c("estimate","p.value")]))
}