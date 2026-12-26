---
title: "Chapter 5. The statistics you need, by hand"
---

[← Chapter 4. The trait, the design and the confounders](04_the_trait_the_design_and_the_confounders.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 6. Your tools and your files →](06_your_tools_and_your_files.md)

# Chapter 5. The statistics you need, by hand

> **In one minute.** A GWAS is one small calculation repeated a million times: fit a straight line, get a **slope** (the effect), a **standard error** (the uncertainty) and a **p-value** (how surprising it is). Do it once by hand and the rest of the book is easy.

## Step 1. A line through three groups

We use rs7216389 again. The table gives the number of people and the mean *ORMDL3* activity for each dosage of T.


``` r
d <- fread("../data/example_rs7216389.tsv")
s <- d[, .(n = .N, mean = mean(ORMDL3)), keyby = dosage]
s[, .(dosage, n, mean = round(mean, 3))]
```

```
   dosage  n  mean
1:      0 25 9.112
2:      1 59 9.384
3:      2 23 9.653
```

The line is

$$\text{trait}=a+b\times\text{dosage}$$

Here **b is the effect size**: the change in the trait for each extra T. The rule for the best line is:

$$b=\frac{\sum (x-\bar{x})(y-\bar{y})}{\sum (x-\bar{x})^2}$$

In words: *do x and y move together, compared with how much x moves at all?*

**The means.** The average dosage of all 107 people is 0.981 and the average activity is 9.378.

| Dosage x | People n | x − mean | Activity − mean | n × (x − mean)² | n × product |
|---|---|---|---|---|---|
| 0 | 25 | -0.981 | -0.267 | 24.07 | 6.54 |
| 1 | 59 | 0.019 | 0.006 | 0.02 | 0.01 |
| 2 | 23 | 1.019 | 0.275 | 23.87 | 6.44 |
| **Sum** | 107 | | | **47.96** | **12.99** |

$$b=\frac{12.99}{47.96}=0.271$$

Each extra T goes with 0.271 units more *ORMDL3* on the log2 scale. That is 2 to the power 0.271, or about 21% more RNA per copy.

## Step 2. How sure are we?

If we had studied other people, the slope would be a little different. The **standard error** (SE) says how much it would typically vary.

$$SE=\sqrt{\frac{\text{leftover variance around the line}}{\sum (x-\bar{x})^2}}$$

A small SE needs little scatter around the line and many people with different genotypes.

$$SE=\sqrt{\frac{0.0676}{47.96}}=0.0375\qquad t=\frac{b}{SE}=\frac{0.271}{0.0375}=7.21$$

The slope is 7.2 standard errors away from zero. Anything beyond about 2 is unusual by chance. The 95% confidence interval is roughly b ± 2 × SE, from 0.20 to 0.35.

The computer agrees:


``` r
round(summary(lm(ORMDL3 ~ dosage, data = d))$coefficients, 4)
```

```
            Estimate Std. Error  t value Pr(>|t|)
(Intercept)   9.1125     0.0446 204.3173        0
dosage        0.2708     0.0375   7.2129        0
```

## Step 3. The p-value

The **p-value** answers one question: *if this SNP had no effect at all, how often would we see a slope at least this extreme?*

Here p = 8.8e-11. It is not "the probability that the result is false". It says that chance alone almost never produces such data.

You can see chance at work. Shuffle the trait values among the people, so that no link can remain, and compute the slope again. Do this 10,000 times.


``` r
set.seed(1)
x <- d$dosage - mean(d$dosage)
shuffled <- replicate(10000, sum(x * sample(d$ORMDL3)) / sum(x^2))
range(round(shuffled, 3))
```

```
[1] -0.209  0.176
```

In 10,000 shuffles the slope never comes near 0.27.

## Step 4. The price of asking a million times

Throw a coin ten times. Ten heads is a surprise. Now let a million people do it. About a thousand of them will get ten heads, and none is a magician.

A GWAS asks a million questions. At p < 0.05, about 50,000 SNPs would "succeed" by chance. So we divide the limit by the number of independent tests. This is the **Bonferroni correction**:

$$\frac{0.05}{1{,}000{,}000}=5\times10^{-8}$$

This is the famous **genome-wide significance** limit. One million is the estimated number of independent tests in people of European ancestry; for African ancestry it is about two million ([Pe'er et al. 2008](https://doi.org/10.1002/gepi.20303)).

<details markdown="1">
<summary>Show the code that draws this figure</summary>

``` r
a <- ggplot(d, aes(dosage, ORMDL3)) + geom_jitter(width = .07, height = 0, size = 1, colour = blue, alpha = .7) + geom_abline(intercept = coef(f)[1], slope = coef(f)[2], colour = red, linewidth = .9) + scale_x_continuous(breaks = 0:2) +
  labs(x = "Copies of T", y = "ORMDL3 activity (log2)", title = "The slope is the effect", tag = "a")
b1 <- ggplot(data.table(shuffled), aes(shuffled)) + geom_histogram(binwidth = .01, fill = "grey70") + geom_vline(xintercept = b, colour = red, linewidth = .9) + annotate("text", x = b - .012, y = 1250, label = "real slope", colour = red, size = 2.8, hjust = 1) +
  labs(x = "Slope after shuffling the trait", y = "Shuffles", title = "What chance can do", tag = "b")
save_fig(a + b1, "fig05_regression", 7.2, 2.8)
```


</details>

![Regression line and shuffled slopes](../figures/fig05_regression.png)

**Figure 1.** (a) The line of best fit through all people. (b) Slopes from 10,000 shuffles of the same data, compared with the real one.

## For yes/no traits: odds and the odds ratio

A line does not suit a yes/no trait, because it would predict probabilities below 0 or above 1. **Logistic regression** works with the **odds** instead:

$$\text{odds}=\frac{\text{chance of disease}}{\text{chance of no disease}}\qquad \log(\text{odds})=a+b\times\text{dosage}$$

The effect is reported as the **odds ratio**, OR = eᵇ. OR = 1 means no effect. OR = 1.30 means that each copy multiplies the odds by 1.30. You will compute one by hand in Chapter 14.

## Mistakes to avoid

**A small p-value is not a large effect.** With a million people, a useless effect can have p = 10⁻²⁰. Read the effect size and its confidence interval first.

**p = 0.06 does not prove "no effect".** It may only mean that the study was small.

**Significant effects in small studies are often too large.** You only notice the ones that chance pushed up. This is the **winner's curse**, and it is one reason to replicate (Chapter 17).

## Check yourself

1. Slope 0.10, SE 0.02. What is t? Is it significant at the genome-wide limit? (t must be about 5.5 or more.)
2. You test 20 SNPs only. Which limit would you use?

<details markdown="1">
<summary>Answers</summary>

1. t = 5.0. It is close, but not below 5 × 10⁻⁸.
2. 0.05 / 20 = 0.0025.

</details>

## References

- Pe'er I, Yelensky R, Altshuler D, Daly MJ. Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genet Epidemiol*. 2008;32(4):381-5. [doi:10.1002/gepi.20303](https://doi.org/10.1002/gepi.20303).

---

[← Chapter 4. The trait, the design and the confounders](04_the_trait_the_design_and_the_confounders.md) &nbsp;·&nbsp; [Contents](../index.md) &nbsp;·&nbsp; [Chapter 6. Your tools and your files →](06_your_tools_and_your_files.md)
