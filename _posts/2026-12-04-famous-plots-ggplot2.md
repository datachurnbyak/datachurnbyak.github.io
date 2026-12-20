---
lng_pair: id_famous_plots_ggplot2
title: "Ten famous plots from 1821 to 2020, rebuilt in ggplot2 from easiest to hardest"
author: "Amrit Koirala"
category: "Data visualization"
tags: ["ggplot2", "data visualization", "history of statistics", "grammar of graphics", "r"]
img: ":famous-plots-ggplot2/dubois-plot-1.png"
date: 2026-12-04 09:00:00 -0600
meta_modify_date: 2026-12-04 09:00:00 -0600
meta_description: "Warming stripes, Keeling, Anscombe, Galton, Playfair, COVID log charts, Nightingale, Snow, Minard and Du Bois, rebuilt in ggplot2 with real data."
---

### Introduction

<!-- outline-start -->Some charts changed what people thought a chart could do. Playfair turned a table into a line, Snow used a map to find the cause of an outbreak, Nightingale used one to change army policy, and in 2018 a strip of coloured bars with no axes at all became the best-known picture of climate change. In this post I rebuild ten of them in ggplot2 from the original (or closest public) data, ordered from the easiest to the hardest to recreate.<!-- outline-end -->

For each plot I write a short note on what made it different and what it started, then spend most of the space on the ggplot2 features that rebuild it: which geom, which scale, which coordinate system, and the small tricks (layer order, a square-root scale, a hand-computed spiral) that the defaults do not give you.

> Which part of the grammar of graphics does each famous chart lean on, and where do the defaults stop being enough?

All the data is public. Five datasets come with the `HistData` and `datasauRus` packages, and five are downloaded once and cached.

### Background

ggplot2 builds a plot from independent parts (Wickham 2010):

- **data** and **aesthetic mappings** (`aes()`: which column goes to x, y, colour, size, linewidth),
- **geoms**, the marks (`geom_line`, `geom_col`, `geom_path`, `geom_tile`),
- **stats**, which compute something before drawing (`stat_ellipse`, `geom_smooth`),
- **scales**, which turn data values into positions and colours (`scale_y_log10`, `scale_y_sqrt`, `scale_fill_distiller`),
- **coordinates** (`coord_polar`, `coord_equal`),
- **facets** (small multiples) and **themes** (everything that is not data).

The famous plots are a good test because each one pushes on a different part. The warming stripes need only a geom and a colour scale. Minard needs a geom whose width changes along a path and a second panel aligned to the first. The Du Bois spiral needs geometry that no geom has, so we compute it ourselves.

**How I ranked them.** Not by the number of lines, but by how far each one goes beyond the defaults: one layer and a scale is easy; data reshaping and direct labels are medium; a non-Cartesian coordinate system with a scale chosen so area is honest, a tessellation, a variable-width path, or hand-computed geometry is hard.

A small helper downloads each file once into `data/`:

{% capture text-capture %}

``` r
dir.create("data", showWarnings = FALSE)
get_data <- function(url, file) {
  path <- file.path("data", file)
  if (!file.exists(path)) download.file(url, path, mode = "wb")
  path
}
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-get-data-2" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

### 1. Warming stripes (Ed Hawkins, 2018)

#### Why it was different

Ed Hawkins took 168 years of global temperature and removed everything a chart is supposed to have: no axis, no numbers, no title, no legend. Each year is a vertical stripe coloured from blue (cooler than the 1971–2000 average) to red (warmer). It works because the one thing it shows, a shift from blue to red, needs no reading. The stripes spread from a blog post to magazine covers, buildings, football shirts and the \#ShowYourStripes campaign, and made the case that a chart can be a symbol rather than a measurement. Many "data as an icon" designs since then follow the same idea: one variable, one colour scale, no decoration.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| one stripe per year | `geom_tile()` with `x = year` and a constant `y` |
| blue to red, centred on zero | `scale_fill_distiller(palette = "RdBu", limits = c(-m, m))` |
| stripes touching the edges | `scale_x_continuous(expand = c(0, 0))` |
| nothing else | `theme_void()`, `guide = "none"` |

The data is the HadCRUT5 global annual temperature anomaly from the Met Office (Morice et al. 2021). Hawkins colours each year relative to the 1971–2000 mean, so we re-centre:

{% capture text-capture %}

``` r
temp <- read.csv(get_data(
  "https://www.metoffice.gov.uk/hadobs/hadcrut5/data/HadCRUT.5.0.2.0/analysis/diagnostics/HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv",
  "hadcrut5_global_annual.csv"))
temp <- setNames(temp[, 1:2], c("year", "anomaly"))
temp <- subset(temp, year <= 2025)               # complete years only
temp$anomaly <- temp$anomaly - mean(temp$anomaly[temp$year %in% 1971:2000])
range(temp$year)
round(range(temp$anomaly), 2)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-stripes-data-3" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## [1] 1850 2025
    ## [1] -0.75  1.04

{% capture text-capture %}

``` r
m <- max(abs(temp$anomaly))
p_stripes <- ggplot(temp, aes(x = year, y = 1, fill = anomaly)) +
  geom_tile(width = 1) +
  scale_fill_distiller(palette = "RdBu", limits = c(-m, m), guide = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  theme_void()
p_stripes
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-stripes-plot-4" button-text="Show/hide R code for fig 1" toggle-text=text-capture footer="done!" %}

![fig 1: Warming stripes, 1850-2025, HadCRUT5 relative to 1971-2000](:famous-plots-ggplot2/stripes-plot-1.png)

*fig 1: Warming stripes, 1850-2025, HadCRUT5 relative to 1971-2000*

Two details carry the whole chart. First, `limits = c(-m, m)` makes the colour scale symmetric, so white sits exactly at the 1971–2000 average; with the default limits the midpoint would be the middle of the data range and the colours would lie. Second, `scale_fill_distiller()` interpolates a ColorBrewer palette for continuous data (the `_brewer` version is for discrete data, `_fermenter` for binned). The coldest year is -0.75 °C and the warmest 1.04 °C relative to the baseline, and no one needs those numbers to read fig 1.

### 2. The Keeling curve (Charles David Keeling, 1958 onwards)

#### Why it was different

In March 1958 Keeling started measuring carbon dioxide on Mauna Loa in Hawaii, far from cities and forests, with an instrument precise enough to see small changes. Within a few years the record showed two things at once: a yearly saw-tooth (plants in the northern hemisphere take up CO₂ in summer and release it in winter) and a steady rise underneath. It was the first direct evidence that CO₂ in the atmosphere was increasing. The chart became the model for long-term monitoring records: one carefully calibrated measurement, kept going for decades, plotted as a simple line, often with an inset that zooms into one year of the cycle.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| monthly values and the trend | two `geom_line()` layers mapping different columns to `y` |
| subscript in the axis label | `labs(y = expression(CO[2]~...))` (plotmath) |
| zoomed seasonal cycle | a second ggplot placed with `patchwork::inset_element()` |

NOAA's Global Monitoring Laboratory publishes the monthly Mauna Loa record, including a deseasonalized column:

{% capture text-capture %}

``` r
co2 <- read.csv(get_data("https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_mm_mlo.csv",
                         "co2_mm_mlo.csv"), comment.char = "#")
co2 <- subset(co2, year <= 2025, select = c(year, month, decimal.date, average, deseasonalized))
head(co2, 3)
annual <- aggregate(average ~ year, data = subset(co2, year >= 1959), FUN = mean)
annual[annual$year %in% c(1959, 1990, 2025), ]
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-keeling-data-5" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ##   year month decimal.date average deseasonalized
    ## 1 1958     3     1958.203  315.71         314.44
    ## 2 1958     4     1958.288  317.45         315.16
    ## 3 1958     5     1958.370  317.51         314.69
    ##    year  average
    ## 1  1959 315.9817
    ## 32 1990 354.4525
    ## 67 2025 427.3492

{% capture text-capture %}

``` r
library(patchwork)
p_keeling <- ggplot(co2, aes(x = decimal.date)) +
  geom_line(aes(y = average), colour = "#C0392B", linewidth = 0.4) +
  geom_line(aes(y = deseasonalized), colour = "black", linewidth = 0.7) +
  scale_x_continuous(breaks = seq(1960, 2020, 10)) +
  labs(x = NULL, y = expression(CO[2]~"mole fraction (ppm)")) +
  theme_minimal(base_size = 12)

p_cycle <- ggplot(subset(co2, year == 2025), aes(month, average)) +
  geom_line(colour = "#C0392B") +
  geom_point(colour = "#C0392B", size = 1) +
  scale_x_continuous(breaks = c(1, 4, 7, 10), labels = month.abb[c(1, 4, 7, 10)]) +
  labs(x = NULL, y = NULL, title = "One year: 2025") +
  theme_bw(base_size = 8)

p_keeling + inset_element(p_cycle, left = 0.02, bottom = 0.55, right = 0.38, top = 0.98)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-keeling-plot-6" button-text="Show/hide R code for fig 2" toggle-text=text-capture footer="done!" %}

![fig 2: The Keeling curve, Mauna Loa monthly CO2 1958-2025, with one year's cycle as an inset](:famous-plots-ggplot2/keeling-plot-1.png)

*fig 2: The Keeling curve, Mauna Loa monthly CO2 1958-2025, with one year's cycle as an inset*

The annual mean went from 315.98 ppm in 1959 to 427.35 ppm in 2025. The trick worth knowing here is that ggplot2 does not need the data in long format to draw two lines: two layers can each map a different column to `y`. Long format (one `series` column mapped to `colour`) is better when you want a legend; here direct colour is enough. `inset_element()` places a complete ggplot inside another one in panel coordinates (0 to 1), which is how the original chart showed the seasonal cycle.

### 3. Anscombe's quartet (Francis Anscombe, 1973)

#### Why it was different

Anscombe built four small datasets with nearly the same mean, variance, correlation and regression line, then plotted them: one is a clean linear relationship, one a curve, one a line with a single outlier, and one is a vertical stack with a single point that creates the whole correlation. His argument in *The American Statistician* was that graphs are not decoration for the "real" numerical analysis; they are part of it. The quartet is now in almost every statistics course, and in 2017 Matejka and Fitzmaurice extended it to the Datasaurus Dozen: thirteen datasets, including a dinosaur, with the same summary statistics.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| four datasets stored side by side as `x1..x4, y1..y4` | `pivot_longer(names_pattern = "(.)(.)")` with `.value` |
| one panel per dataset | `facet_wrap(~ set)` |
| the same fitted line in every panel | `geom_smooth(method = "lm", fullrange = TRUE)` |

The data ships with R as `anscombe`, in a wide layout that ggplot2 cannot facet. `pivot_longer()` with the special name `.value` splits each column name into the variable (`x` or `y`) and the set number:

{% capture text-capture %}

``` r
ans <- anscombe |>
  mutate(obs = row_number()) |>
  pivot_longer(-obs, names_to = c(".value", "set"), names_pattern = "(.)(.)")
head(ans, 4)
ans |>
  group_by(set) |>
  summarise(mean_x = mean(x), mean_y = mean(y), sd_x = sd(x), sd_y = sd(y),
            r = cor(x, y), slope = coef(lm(y ~ x))[2]) |>
  mutate(across(-set, ~ round(.x, 2)))
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-anscombe-data-7" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## # A tibble: 4 × 4
    ##     obs set       x     y
    ##   <int> <chr> <dbl> <dbl>
    ## 1     1 1        10  8.04
    ## 2     1 2        10  9.14
    ## 3     1 3        10  7.46
    ## 4     1 4         8  6.58
    ## # A tibble: 4 × 7
    ##   set   mean_x mean_y  sd_x  sd_y     r slope
    ##   <chr>  <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl>
    ## 1 1          9    7.5  3.32  2.03  0.82   0.5
    ## 2 2          9    7.5  3.32  2.03  0.82   0.5
    ## 3 3          9    7.5  3.32  2.03  0.82   0.5
    ## 4 4          9    7.5  3.32  2.03  0.82   0.5

The four rows agree to two decimals. Now the plot:

{% capture text-capture %}

``` r
p_anscombe <- ggplot(ans, aes(x, y)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, fullrange = TRUE,
              colour = "grey50", linewidth = 0.6) +
  geom_point(size = 2.5, colour = "#0072B2") +
  facet_wrap(~ set, labeller = label_both) +
  scale_x_continuous(limits = c(3, 20)) +
  theme_bw(base_size = 12)
p_anscombe
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-anscombe-plot-8" button-text="Show/hide R code for fig 3" toggle-text=text-capture footer="done!" %}

![fig 3: Anscombe's quartet, same statistics and same regression line](:famous-plots-ggplot2/anscombe-plot-1.png)

*fig 3: Anscombe's quartet, same statistics and same regression line*

`fullrange = TRUE` extends each fitted line across the whole x scale rather than stopping at the data, which makes it obvious that all four panels carry the same line. Because facets share scales by default, the eye can compare the panels directly; `scales = "free"` would hide exactly what Anscombe wanted to show. The Datasaurus Dozen is the same recipe with thirteen panels:

{% capture text-capture %}

``` r
library(datasauRus)
datasaurus_dozen |>
  group_by(dataset) |>
  summarise(mean_x = mean(x), mean_y = mean(y), r = cor(x, y)) |>
  summarise(across(-dataset, ~ paste(f2(min(.x)), "to", f2(max(.x)))))

ggplot(datasaurus_dozen, aes(x, y)) +
  geom_point(size = 0.6, colour = "#0072B2") +
  facet_wrap(~ dataset, ncol = 5) +
  coord_equal() +
  theme_void() +
  theme(strip.text = element_text(size = 9, margin = margin(b = 3)))
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-datasaurus-plot-9" button-text="Show/hide R code for fig 4" toggle-text=text-capture footer="done!" %}

![fig 4: The Datasaurus Dozen, thirteen datasets with the same means, SDs and correlation](:famous-plots-ggplot2/datasaurus-plot-1.png)

*fig 4: The Datasaurus Dozen, thirteen datasets with the same means, SDs and correlation*

    ## # A tibble: 1 × 3
    ##   mean_x         mean_y         r             
    ##   <chr>          <chr>          <chr>         
    ## 1 54.26 to 54.27 47.83 to 47.84 -0.07 to -0.06

### 4. Regression to the mean (Francis Galton, 1886)

#### Why it was different

Galton tabulated the heights of 928 adult children against the average height of their two parents (the "mid-parent", with women's heights multiplied by 1.08). When he drew lines through cells with the same count, they formed concentric ellipses, and the line through the centre of each row of the table had a slope of about two thirds: tall parents have children who are tall, but less tall than they are. He called it "regression towards mediocrity". The figure is the origin of regression, of the correlation coefficient that followed from it, and of the idea that a scatterplot is a tool for discovering a relationship rather than just displaying one.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| counts of identical (rounded) heights | `geom_count()` with `scale_size_area()` |
| ellipses of equal frequency | `stat_ellipse(type = "norm", level = ...)` |
| the line of no regression | `geom_abline(slope = 1, intercept = 0)` |
| child-on-parent regression | `geom_smooth(method = "lm")` |
| parent-on-child regression in the same axes | `geom_abline()` with the inverted coefficients |
| equal units on both axes | `coord_equal()` |

`HistData::Galton` is Galton's own table. The heights were recorded in bins, so many points sit on top of each other:

{% capture text-capture %}

``` r
library(HistData)
head(Galton, 3)
nrow(Galton); nrow(distinct(Galton))
fit_cp <- lm(child ~ parent, data = Galton)   # child on mid-parent
fit_pc <- lm(parent ~ child, data = Galton)   # mid-parent on child
round(c(child_on_parent = coef(fit_cp)[2], parent_on_child = coef(fit_pc)[2]), 3)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-galton-data-10" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ##   parent child
    ## 1   70.5  61.7
    ## 2   68.5  61.7
    ## 3   65.5  61.7
    ## [1] 928
    ## [1] 102
    ## child_on_parent.parent  parent_on_child.child 
    ##                  0.646                  0.326

Only 102 of the 928 pairs are distinct, which is why `geom_point()` would hide most of the data and `geom_count()` is the right geom. The slope of child on mid-parent is 0.65, close to Galton's two thirds.

{% capture text-capture %}

``` r
p_galton <- ggplot(Galton, aes(parent, child)) +
  geom_count(colour = "grey40", alpha = 0.7) +
  scale_size_area(max_size = 7, name = "Children") +
  stat_ellipse(type = "norm", level = 0.5, colour = "#0072B2") +
  stat_ellipse(type = "norm", level = 0.9, colour = "#0072B2", linetype = "dotted") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#D55E00") +
  geom_abline(intercept = -coef(fit_pc)[1] / coef(fit_pc)[2], slope = 1 / coef(fit_pc)[2],
              colour = "#009E73") +
  coord_equal() +
  labs(x = "Mid-parent height (inches)", y = "Child height (inches)") +
  theme_minimal(base_size = 12)
p_galton
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-galton-plot-11" button-text="Show/hide R code for fig 5" toggle-text=text-capture footer="done!" %}

![fig 5: Galton's family heights: counts, normal ellipses, and the two regression lines](:famous-plots-ggplot2/galton-plot-1.png)

*fig 5: Galton's family heights: counts, normal ellipses, and the two regression lines*

The orange line (child on parent) is flatter than the dashed y = x line, and the green line (parent on child, drawn in the same axes by solving `parent = a + b * child` for `child`) is steeper. Both regressions pull toward the mean; they only coincide when the correlation is 1. `stat_ellipse(type = "norm")` fits a bivariate normal to the points and draws the contour that holds the given proportion of it, which is what Galton's smoothed ellipses were. `coord_equal()` matters here: with unequal units the ellipses and the 45° line would be distorted and the regression effect harder to see.

### 5. Wheat prices and wages (William Playfair, 1821)

#### Why it was different

Playfair invented the line chart and the bar chart (1786) and the pie chart (1801). Before him, economic data was published as tables. This 1821 chart, from a letter on agricultural distress, puts 250 years of wheat prices (bars, shillings per quarter) and a good mechanic's weekly wage (a line with a shaded area beneath, shillings per week) on one scale, with a timeline of the monarchs across the top. Playfair wanted to show that wheat had become cheaper relative to labour. It is an early example of combining bar, area and line marks with a timeline of context, now the standard layout of any economic chart with recessions or administrations shaded in the background. It also shows a classic pitfall: two quantities in different units on one axis.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| wheat price bars | `geom_col()` |
| wage line with a shaded area under it | `geom_area()` then `geom_line()` |
| reigns of monarchs as a timeline | `geom_rect()` and `geom_text()` from a second data frame |
| Commonwealth shown in a different fill | `aes(fill = ...)` on the rectangles only, `scale_fill_manual()` |
| axis on the right, as in the original | `scale_y_continuous(position = "right")` |
| paper colour and fine grid | `theme(plot.background, panel.grid...)` |

{% capture text-capture %}

``` r
tail(Wheat, 4)
monarchs <- Wheat.monarchs |>
  mutate(ymin = ifelse(row_number() %% 2 == 1, 103, 111),  # alternate rows so names do not collide
         mid = (start + end) / 2)
head(monarchs, 3)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-playfair-data-12" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ##    Year Wheat Wages
    ## 50 1810    99    30
    ## 51 1815    78    NA
    ## 52 1820    54    NA
    ## 53 1821    54    NA
    ##        name start  end commonwealth ymin  mid
    ## 1 Elizabeth  1565 1603            0  103 1584
    ## 2   James I  1603 1625            0  111 1614
    ## 3 Charles I  1625 1649            0  103 1637

Wages stop in 1810 (`NA` after that), so the area and line layers need `na.rm = TRUE`.

{% capture text-capture %}

``` r
parchment <- "#F3EBDD"
p_playfair <- ggplot(Wheat, aes(x = Year)) +
  geom_col(aes(y = Wheat), width = 4.4, fill = "grey30", colour = "grey15", linewidth = 0.1) +
  geom_area(aes(y = Wages), fill = "#9EC5D9", alpha = 0.8, na.rm = TRUE) +
  geom_line(aes(y = Wages), colour = "#C0392B", linewidth = 1.1, na.rm = TRUE) +
  geom_rect(data = monarchs, inherit.aes = FALSE, colour = "grey20", linewidth = 0.2,
            aes(xmin = start, xmax = end, ymin = ymin, ymax = ymin + 3, fill = factor(commonwealth))) +
  geom_text(data = monarchs, inherit.aes = FALSE, size = 2.4,
            aes(x = mid, y = ymin + 5, label = name)) +
  scale_fill_manual(values = c("0" = "white", "1" = "grey30"), guide = "none") +
  scale_x_continuous(breaks = seq(1560, 1820, 20), expand = c(0.01, 0)) +
  scale_y_continuous(breaks = seq(0, 100, 10), position = "right",
                     name = "Shillings (wheat per quarter, wages per week)") +
  coord_cartesian(clip = "off") +
  labs(x = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = parchment, colour = NA),
        panel.grid.major = element_line(colour = "grey70", linewidth = 0.2),
        panel.grid.minor = element_blank())
p_playfair
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-playfair-plot-13" button-text="Show/hide R code for fig 6" toggle-text=text-capture footer="done!" %}

![fig 6: Playfair's wheat prices (bars) and weekly wages (line), 1565-1821, with the reigns above](:famous-plots-ggplot2/playfair-plot-1.png)

*fig 6: Playfair's wheat prices (bars) and weekly wages (line), 1565-1821, with the reigns above*

Three features do most of the work. **Layer order is drawing order**: bars first, then the blue area, then the red line, so the wage band sits over the bars as it does in the original. **Each layer can have its own data**: the reign rectangles come from `monarchs`, and `inherit.aes = FALSE` stops them from looking for the `Year` column the plot-level `aes()` asks for. **A scale only applies where it is mapped**: `fill` is mapped only in the `geom_rect()` layer, so `scale_fill_manual()` colours the Commonwealth without touching the bars, whose fill is a fixed value. If you want the two series on honest separate scales, `sec.axis = sec_axis(~ . * k)` adds a transformed second axis, but Playfair did not, and that is part of what makes this chart a lesson.

### 6. COVID-19 trajectories on a log scale (John Burn-Murdoch, 2020)

#### Why it was different

In March 2020 the Financial Times started publishing a chart of cumulative COVID-19 deaths by country, updated every day. Two choices made it different from the usual "cases by date" chart. Each country's line starts on the day it passed a threshold (here the 10th death), so countries are compared at the same stage of their outbreak rather than on the same date. And the y axis is logarithmic, so a constant growth rate is a straight line, with dashed guides showing what "doubles every 2 days" or "every week" looks like. Millions of readers learned to read a log scale from it, and the chart was revised in public from reader feedback. It set the pattern for pandemic dashboards and for live, iterative data journalism.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| align countries by days since the 10th death | `group_by()` + `mutate(day = date - min(date))` |
| logarithmic y axis with readable labels | `scale_y_log10(labels = scales::label_comma())` |
| doubling-time guides | `geom_line()` on a computed data frame, `linetype = "dashed"` |
| grey context lines, coloured focus lines | two `geom_line()` layers, the second on a filtered subset |
| labels at the end of each line instead of a legend | `ggrepel::geom_text_repel(direction = "y", xlim = ...)` |

The FT charts used the Johns Hopkins CSSE time series (Dong et al. 2020), which is daily for this period. The file has one column per date and several rows for countries reported by province, so we reshape and sum:

{% capture text-capture %}

``` r
jhu <- read.csv(get_data(
  "https://raw.githubusercontent.com/CSSEGISandData/COVID-19/master/csse_covid_19_data/csse_covid_19_time_series/time_series_covid19_deaths_global.csv",
  "jhu_deaths_global.csv"), check.names = FALSE)
deaths <- jhu |>
  select(-`Province/State`, -Lat, -Long) |>
  rename(country = `Country/Region`) |>
  pivot_longer(-country, names_to = "date", values_to = "deaths") |>
  mutate(date = as.Date(date, format = "%m/%d/%y")) |>
  group_by(country, date) |>
  summarise(deaths = sum(deaths), .groups = "drop")
dim(deaths)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-covid-data-14" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## [1] 229743      3

{% capture text-capture %}

``` r
traj <- deaths |>
  filter(deaths >= 10) |>
  group_by(country) |>
  mutate(day = as.numeric(date - min(date))) |>
  filter(min(date) <= as.Date("2020-03-31"), day <= 60) |>   # outbreaks that started by end of March
  ungroup() |>
  mutate(country = recode(country, US = "United States", "Korea, South" = "South Korea"))
focus <- c("Italy", "Spain", "United States", "United Kingdom", "France", "South Korea", "Japan")
traj |>
  filter(country %in% focus) |>
  group_by(country) |>
  summarise(tenth_death = min(date), deaths_day_30 = deaths[day == 30]) |>
  arrange(desc(deaths_day_30))
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-covid-traj-15" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## # A tibble: 7 × 3
    ##   country        tenth_death deaths_day_30
    ##   <chr>          <date>              <int>
    ## 1 Spain          2020-03-07          13341
    ## 2 United Kingdom 2020-03-08          12977
    ## 3 United States  2020-03-04           9985
    ## 4 France         2020-03-07           8914
    ## 5 Italy          2020-02-25           8215
    ## 6 South Korea    2020-02-25            131
    ## 7 Japan          2020-03-09            105

62 countries passed 10 deaths by the end of March 2020. Thirty days after its 10th death, South Korea had 131 deaths and Spain 13,341. The doubling guides are just $$10 \times 2^{t/d}$$ for a doubling time of $$d$$ days, computed on a grid of days:

{% capture text-capture %}

``` r
guides <- expand_grid(doubling = c(2, 3, 7), day = 0:60) |>
  mutate(deaths = 10 * 2^(day / doubling)) |>
  filter(deaths <= max(traj$deaths))
guide_labels <- guides |> group_by(doubling) |> slice_max(day) |>
  mutate(label = ifelse(doubling == 7, "doubles every week", paste("doubles every", doubling, "days")))
ends <- traj |> filter(country %in% focus) |> group_by(country) |> slice_max(day)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-covid-guides-16" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

{% capture text-capture %}

``` r
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#D55E00", "#0072B2", "#CC79A7", "#000000")
p_covid <- ggplot(traj, aes(day, deaths, group = country)) +
  geom_line(data = guides, aes(group = doubling), linetype = "dashed", colour = "grey60") +
  geom_text(data = guide_labels, aes(label = label, group = doubling), colour = "grey45",
            size = 2.8, hjust = 1.05, vjust = -0.4) +
  geom_line(colour = "grey82", linewidth = 0.4) +
  geom_line(data = filter(traj, country %in% focus), aes(colour = country), linewidth = 1) +
  geom_point(data = ends, aes(colour = country), size = 1.5) +
  ggrepel::geom_text_repel(data = ends, aes(label = country, colour = country), size = 3.2,
                           direction = "y", hjust = 0, nudge_x = 2, xlim = c(61, NA),
                           segment.colour = "grey70", min.segment.length = 0) +
  scale_y_log10(labels = scales::label_comma(), breaks = 10^(1:5)) +
  scale_x_continuous(breaks = seq(0, 60, 10)) +
  scale_colour_manual(values = okabe, guide = "none") +
  coord_cartesian(xlim = c(0, 76), clip = "off") +
  labs(x = "Days since the 10th death", y = "Cumulative deaths (log scale)") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())
p_covid
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-covid-plot-17" button-text="Show/hide R code for fig 7" toggle-text=text-capture footer="done!" %}

![fig 7: Cumulative COVID-19 deaths by days since the 10th death, log scale, first 60 days](:famous-plots-ggplot2/covid-plot-1.png)

*fig 7: Cumulative COVID-19 deaths by days since the 10th death, log scale, first 60 days*

The key feature is `scale_y_log10()`: it transforms the data before any stat is computed, so a straight line on the plot is exponential growth, and the dashed guides are straight lines too. (`coord_trans(y = "log10")` would transform after the stats instead, which matters when you add `geom_smooth()`.) The "highlight" effect is two layers of the same geom: every country in light grey first, the focus countries on top in colour. The `gghighlight` package wraps this in one function, but doing it by hand shows that it is nothing more than layer order. Direct labels replace the legend: `geom_text_repel()` with `direction = "y"` only moves labels up and down, `xlim = c(61, NA)` keeps them to the right of the data, and `clip = "off"` lets them sit outside the panel.

### 7. The rose diagram (Florence Nightingale, 1858)

#### Why it was different

Nightingale and William Farr compiled the monthly death rates of the British army in the Crimean War and drew them as polar area diagrams, one wedge per month. Blue wedges are deaths from preventable diseases ("zymotic" diseases such as cholera and typhus), red are deaths from wounds, and black from other causes. The blue areas dwarf the red: most soldiers died of disease in hospital, not of their wounds. The diagram was made to persuade Parliament and the public, and it helped bring sanitary reform to military hospitals. It is the best-known early use of a chart as an argument for a policy, which is now what most charts in reports and newspapers are for.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| one wedge per month | `geom_col(width = 1)` on a discrete month axis |
| wedges around a circle, starting on the left | `coord_polar(start = -pi/2)` and `scale_x_discrete(expand = c(0, 0))` |
| area (not radius) proportional to the death rate | `scale_y_sqrt()` |
| wedges overlaid from the centre, largest behind | one layer per size rank, drawn largest first |
| the two years side by side | `facet_wrap(~ period)` |

A wedge with angle $$\Delta\theta$$ and radius $$r$$ has area

$$
A = \frac{\Delta\theta}{2} r^2
$$

so if the bar length (radius) is proportional to the death rate, the area grows with its square, and January 1855 looks far worse than it was relative to other months. Nightingale made the **area** proportional to the rate, so $$r \propto \sqrt{\text{rate}}$$. In ggplot2 that is `scale_y_sqrt()`, which transforms the radius before drawing.

`HistData::Nightingale` has the annual death rate per 1,000 for each cause. We reshape to one row per month and cause and rank the causes within each month:

{% capture text-capture %}

``` r
night <- Nightingale |>
  select(Date, Month, Disease.rate, Wounds.rate, Other.rate) |>
  pivot_longer(ends_with(".rate"), names_to = "cause", values_to = "rate") |>
  mutate(cause  = sub(".rate", "", cause, fixed = TRUE),
         Month  = factor(Month, levels = month.abb[c(4:12, 1:3)]),   # April first, as in the original
         period = ifelse(Date < as.Date("1855-04-01"), "April 1854 to March 1855",
                         "April 1855 to March 1856"),
         period = factor(period, levels = c("April 1855 to March 1856", "April 1854 to March 1855"))) |>
  group_by(Date) |>
  mutate(draw = rank(-rate, ties.method = "first")) |>   # 1 = largest, drawn first
  ungroup()
night |> filter(Month == "Jan") |> select(Date, cause, rate, draw)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-rose-data-18" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## # A tibble: 6 × 4
    ##   Date       cause     rate  draw
    ##   <date>     <chr>    <dbl> <int>
    ## 1 1855-01-01 Disease 1023.      1
    ## 2 1855-01-01 Wounds    30.7     3
    ## 3 1855-01-01 Other    120       2
    ## 4 1856-01-01 Disease   11.4     2
    ## 5 1856-01-01 Wounds     0.5     3
    ## 6 1856-01-01 Other     13       1

In January 1855 the disease rate was 1,023 per 1,000 per year against 31 for wounds.

{% capture text-capture %}

``` r
p_rose <- ggplot(night, aes(x = Month, y = rate, fill = cause)) +
  lapply(1:3, function(k)
    geom_col(data = ~ subset(.x, draw == k), width = 1, position = "identity",
             colour = "grey25", linewidth = 0.2)) +
  coord_polar(start = -pi / 2) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_sqrt() +
  scale_fill_manual(values = c(Disease = "#A9C4D8", Wounds = "#E7A49C", Other = "#4A4A4A"),
                    name = NULL) +
  facet_wrap(~ period) +
  theme_void(base_size = 11) +
  theme(axis.text.x = element_text(size = 8, colour = "grey30"),
        legend.position = "bottom",
        strip.text = element_text(margin = margin(b = 4)),
        plot.background = element_rect(fill = "#F6F0E4", colour = NA))
p_rose
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-rose-plot-19" button-text="Show/hide R code for fig 8" toggle-text=text-capture footer="done!" %}

![fig 8: Nightingale's rose diagrams; wedge area is proportional to the monthly death rate](:famous-plots-ggplot2/rose-plot-1.png)

*fig 8: Nightingale's rose diagrams; wedge area is proportional to the monthly death rate*

This is where the defaults stop helping. `geom_col()` stacks bars by default, which in polar coordinates would put the red wedge on top of the blue one, but Nightingale drew every wedge from the centre. `position = "identity"` does that, and then the order of drawing decides which wedge is hidden. Because the largest cause differs between months, a single layer cannot get it right; instead we pass a **list of three layers** (`lapply()` returns one), each with a function as its `data` argument (`~ subset(.x, draw == k)`) that keeps only the largest, second or third cause of each month. ggplot2 accepts a list of layers with `+` and draws them in order. `scale_x_discrete(expand = c(0, 0))` closes the gap that the discrete axis would otherwise leave at the start of the circle, and `coord_polar(start = -pi/2)` turns the circle so April begins at nine o'clock.

### 8. The cholera map (John Snow, 1854)

#### Why it was different

In late August 1854 cholera killed hundreds of people around Broad Street in Soho, London, within a few days. Most doctors thought cholera spread through bad air. Snow plotted each death as a mark on a street map, added the water pumps, and showed that the deaths clustered around the Broad Street pump; in a later version he drew a line around the area that was closer, by walking distance, to Broad Street than to any other pump. The pump handle was removed on 8 September. The map is the founding image of epidemiology and of using a map to test a hypothesis, not just to show where things are. Disease maps, crime hot-spot maps and much of what is now called spatial data science come from this idea.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| streets as line segments | `geom_path(aes(group = street))` |
| deaths, coloured by nearest pump | `geom_point(aes(colour = ...))` |
| pumps as triangles with labels | `geom_point(shape = 24)` + `ggrepel::geom_text_repel()` |
| areas closest to each pump | `ggforce::geom_voronoi_segment()` with `bound` |
| true proportions of the map | `coord_fixed()` |

`HistData` has Snow's data digitised by Tobler: 578 deaths, 13 pumps and 1241 street segment points. Lets find the nearest pump to each death (by straight-line distance) and count:

{% capture text-capture %}

``` r
dx <- outer(Snow.deaths$x, Snow.pumps$x, "-")
dy <- outer(Snow.deaths$y, Snow.pumps$y, "-")
Snow.deaths$pump <- Snow.pumps$label[apply(sqrt(dx^2 + dy^2), 1, which.min)]
head(sort(table(Snow.deaths$pump), decreasing = TRUE), 4)
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-snow-data-20" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## 
    ##     Broad St      So Soho Crown Chapel   Briddle St 
    ##          359           64           61           27

359 of the 578 deaths (62%) are closer to the Broad Street pump than to any other.

{% capture text-capture %}

``` r
library(ggforce)
box <- c(range(Snow.streets$x), range(Snow.streets$y))
p_snow <- ggplot() +
  geom_path(data = Snow.streets, aes(x, y, group = street), colour = "grey65", linewidth = 0.4) +
  geom_voronoi_segment(data = Snow.pumps, aes(x, y), bound = box,
                       colour = "#0072B2", linetype = "dashed", linewidth = 0.4) +
  geom_point(data = Snow.deaths, aes(x, y, colour = pump == "Broad St"), size = 0.9) +
  geom_point(data = Snow.pumps, aes(x, y), shape = 24, fill = "#0072B2", colour = "white", size = 3) +
  ggrepel::geom_text_repel(data = Snow.pumps, aes(x, y, label = label), size = 2.8,
                           colour = "#0072B2", box.padding = 0.4, seed = 1) +
  scale_colour_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "black"),
                      labels = c(`TRUE` = "nearest pump is Broad St", `FALSE` = "nearest pump is another"),
                      name = NULL) +
  coord_fixed(xlim = c(3, 20), ylim = c(3, 20)) +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom")
p_snow
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-snow-plot-22" button-text="Show/hide R code for fig 9" toggle-text=text-capture footer="done!" %}

![fig 9: Snow's cholera deaths, the pumps, and the Voronoi cells around each pump](:famous-plots-ggplot2/snow-plot-1.png)

*fig 9: Snow's cholera deaths, the pumps, and the Voronoi cells around each pump*

The streets are stored as one row per point with a `street` id, so `aes(group = street)` tells `geom_path()` where one street ends and the next begins; without it ggplot2 would join every street into a single scribble. The Voronoi cells come from `ggforce::geom_voronoi_segment()`, a stat that runs a Delaunay triangulation on the pump positions and draws the boundaries between cells; `bound` clips the outer cells to the map. This is a straight-line approximation of Snow's walking-distance boundary, which followed the streets. `coord_fixed()` keeps one unit of x equal to one unit of y, so the street grid is not stretched. Every layer here has its own data, and the `ggplot()` call has none.

### 9. Napoleon's march on Moscow (Charles Joseph Minard, 1869)

#### Why it was different

Minard drew the French army's 1812 campaign in Russia as a band whose width is the number of men alive. The tan band crosses the Niemen river with 422,000 men (three columns of 340,000, 60,000 and 22,000 in the data below), and the black band of the main column comes back with a few thousand. The band follows the route (latitude and longitude), shows the direction of travel by colour, and a temperature line along the bottom, linked to the retreat by dates, shows the cold that killed the army on the way back. That is six variables in one flat image: size, two dimensions of position, direction, temperature and time. Edward Tufte called it possibly the best statistical graphic ever drawn. It is the classic flow map, the ancestor of Sankey diagrams, and the usual example of putting many variables on one page without making it hard to read.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| band width proportional to survivors | `geom_path(aes(linewidth = survivors))` + `scale_linewidth(range = ...)` |
| smooth joins between segments | `lineend = "round", linejoin = "round"` |
| advance in tan, retreat in black on top | two `geom_path()` layers, retreat drawn last |
| city names without overlaps | `ggrepel::geom_text_repel()` |
| temperature panel aligned to the map | a second ggplot with the same x limits, stacked with `patchwork` (`/`, `plot_layout(heights)`) |

{% capture text-capture %}

``` r
head(Minard.troops, 3)
range(Minard.troops$survivors)
Minard.temp <- Minard.temp |>
  mutate(label = ifelse(is.na(date), paste0(temp, "°"), paste0(temp, "° ", date)))
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-minard-data-23" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ##   long  lat survivors direction group
    ## 1 24.0 54.9    340000         A     1
    ## 2 24.5 55.0    340000         A     1
    ## 3 25.5 54.5    340000         A     1
    ## [1]   4000 340000

{% capture text-capture %}

``` r
x_lim <- c(23.5, 38.2)
p_march <- ggplot(Minard.troops, aes(long, lat)) +
  geom_path(data = ~ subset(.x, direction == "A"), aes(linewidth = survivors, group = group),
            colour = "#D8B88E", lineend = "round", linejoin = "round") +
  geom_path(data = ~ subset(.x, direction == "R"), aes(linewidth = survivors, group = group),
            colour = "#1E1E1E", lineend = "round", linejoin = "round") +
  geom_point(data = Minard.cities, size = 1, colour = "#8B1A1A") +
  ggrepel::geom_text_repel(data = Minard.cities, aes(label = city), size = 2.7,
                           colour = "#8B1A1A", seed = 2, box.padding = 0.3) +
  scale_linewidth(range = c(0.4, 16), guide = "none") +
  scale_x_continuous(limits = x_lim) +
  labs(x = NULL, y = "Latitude") +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank())

p_temp <- ggplot(Minard.temp, aes(long, temp)) +
  geom_path(colour = "grey35") +
  geom_point(size = 1) +
  ggrepel::geom_text_repel(aes(label = label), size = 2.6, nudge_y = -5, direction = "x",
                           segment.colour = "grey70", seed = 3) +
  scale_x_continuous(limits = x_lim) +
  scale_y_continuous(limits = c(-40, 3), breaks = seq(-30, 0, 10)) +
  labs(x = "Longitude", y = "°Réaumur") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

p_march / p_temp + plot_layout(heights = c(3, 1))
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-minard-plot-24" button-text="Show/hide R code for fig 10" toggle-text=text-capture footer="done!" %}

![fig 10: Minard's map of the 1812 campaign; band width is the number of survivors, with the temperature on the retreat below](:famous-plots-ggplot2/minard-plot-1.png)

*fig 10: Minard's map of the 1812 campaign; band width is the number of survivors, with the temperature on the retreat below*

The band is a single feature: `linewidth` is an aesthetic, so mapping `survivors` to it makes each segment of the path as wide as the number of men at its starting point, and `scale_linewidth(range = c(0.4, 16))` sets the thinnest and thickest bands. Without `lineend = "round"` you would see gaps and notches where segments of different widths meet. The data runs from 340,000 men down to 4,000, so the range is wide and the thin end of the retreat really is a line. The two `geom_path()` layers again use layer order (retreat on top) and a function as `data`. The temperature panel is a separate plot: `patchwork` aligns the two panels so the same longitude falls at the same horizontal position, as long as both use the same `scale_x_continuous(limits = ...)`. Minard gave temperatures in degrees Réaumur (0.8 °R per °C), so −30 °R is about −38 °C.

### 10. Assessed value of household and kitchen furniture (W.E.B. Du Bois, 1900)

#### Why it was different

For the 1900 Paris Exposition, W.E.B. Du Bois and his students at Atlanta University made about 60 hand-drawn charts on the lives of Black Americans, especially in Georgia, a generation after slavery. They used bold flat colours (crimson, gold, green, tan, blue on cream paper), hand lettering, and unusual forms: spirals, bars that bend when they run out of room, and fan-shaped maps. In this plate (plate 25; the title is Du Bois's own 1900 wording) the value of furniture owned by Black Georgians, from \$21,186 in 1875 to \$1,434,975 in 1899, is drawn as bars that start at the top and curl inward, so the longest one spirals twice around the centre. The charts were a counter-argument to the racist statistics of the time, made with data and design rather than words. Little known for most of the 20th century, they became widely recognised after the 2018 book by Battle-Baptiste and Rusert and the \#DuBoisChallenge (2021 onwards), and are now studied as early modernist data design.

#### The ggplot2 recipe

| Visual element | ggplot2 feature |
|------------------------------------|------------------------------------|
| bars that spiral inward | **no geom**: compute an Archimedean spiral per bar, draw with `geom_path()` |
| bar length proportional to dollars | cut each spiral at an arc length proportional to its value |
| flat bar ends | `lineend = "butt"`, fixed `linewidth` |
| circular, undistorted | `coord_equal()` |
| year and value labels at the start of each bar | `geom_text(hjust = 1)` from the data frame of years |
| Du Bois colours and cream paper | `scale_colour_manual()`, `theme_void()` + `plot.background` |

There is no "spiral bar" geom, so this is the hardest one: ggplot2 only draws the path, and we compute the geometry. Each bar $$i$$ starts at 12 o'clock with radius $$r_{0,i}$$ and runs clockwise while the radius shrinks steadily with the angle $$\theta$$:

$$
r_i(\theta) = r_{0,i} - b\,\theta, \qquad x = r \sin\theta, \qquad y = r\cos\theta
$$

This is an Archimedean spiral. If the six bars start a distance $$g$$ apart, choosing $$b = 6g / 2\pi$$ makes each bar drop by exactly six gaps per turn, so after one full turn it lands in the free lane inside the band of bars, which is how the original nests. The length of a spiral from angle 0 to $$\Theta$$ is

$$
s(\Theta) = \int_0^{\Theta} \sqrt{r(\theta)^2 + b^2}\; d\theta
$$

and we cut bar $$i$$ where $$s$$ reaches its value times a constant $$k$$ (dollars to length). We pick $$k$$ so the longest bar stops 1.5 units from the centre. The integral is a cumulative sum over a fine grid of angles:

{% capture text-capture %}

``` r
furniture <- read.csv(get_data(
  "https://raw.githubusercontent.com/ajstarks/dubois-data-portraits/master/challenge/challenge07/data.csv",
  "dubois_furniture.csv"), check.names = FALSE)
furniture <- setNames(furniture, c("year", "value"))
gap <- 0.55
b   <- 6 * gap / (2 * pi)
furniture$r0 <- 10 - (seq_len(nrow(furniture)) - 1) * gap   # 1875 outermost
furniture
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-dubois-data-25" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ##   year   value    r0
    ## 1 1875   21186 10.00
    ## 2 1880  498532  9.45
    ## 3 1885  736170  8.90
    ## 4 1890 1173624  8.35
    ## 5 1895 1322694  7.80
    ## 6 1899 1434975  7.25

{% capture text-capture %}

``` r
spiral <- function(r0, b, theta_max = 6 * pi, n = 8000) {
  theta <- seq(0, theta_max, length.out = n)
  r <- r0 - b * theta
  s <- c(0, cumsum(sqrt(r[-1]^2 + b^2) * diff(theta)))   # arc length so far
  data.frame(theta, r, s, x = r * sin(theta), y = r * cos(theta))
}
longest <- spiral(min(furniture$r0), b)
k <- max(longest$s[longest$r >= 1.5]) / max(furniture$value)   # length units per dollar

bars <- furniture |>
  group_by(year) |>
  reframe(spiral(r0, b) |> filter(s <= value * k)) |>
  ungroup()
bars |> group_by(year) |> summarise(points = n(), turns = round(max(theta) / (2 * pi), 2))
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-dubois-spiral-26" button-text="Show/hide R code" toggle-text=text-capture footer="done!" %}

    ## # A tibble: 6 × 3
    ##    year points turns
    ##   <int>  <int> <dbl>
    ## 1  1875     31  0.01
    ## 2  1880    794  0.3 
    ## 3  1885   1296  0.49
    ## 4  1890   2445  0.92
    ## 5  1895   3250  1.22
    ## 6  1899   4645  1.74

The 1875 bar is a stub, 0.01 of a turn, and the 1899 bar makes 1.74 turns.

{% capture text-capture %}

``` r
dubois_cols <- c("1875" = "#DFA3A6", "1880" = "#8E9CC8", "1885" = "#B9A68D",
                 "1890" = "#EDB120", "1895" = "#D8CDBA", "1899" = "#CF2A4F")
furniture$label <- sprintf("%d  ——  $%s", furniture$year, format(furniture$value, big.mark = ",", trim = TRUE))

p_dubois <- ggplot(bars, aes(x, y, group = year, colour = factor(year))) +
  geom_path(linewidth = 4.6, lineend = "butt") +
  geom_text(data = furniture, aes(x = -0.4, y = r0, label = label), inherit.aes = FALSE,
            hjust = 1, size = 2.9, colour = "grey30") +
  scale_colour_manual(values = dubois_cols, guide = "none") +
  coord_equal(clip = "off") +
  labs(title = "ASSESSED VALUE OF HOUSEHOLD AND KITCHEN FURNITURE\nOWNED BY GEORGIA NEGROES.") +
  theme_void() +
  theme(plot.background = element_rect(fill = "#E9DDC9", colour = NA),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 13, lineheight = 1.1,
                                  margin = margin(b = 20)),
        plot.margin = margin(25, 25, 25, 25))
p_dubois
```

{% endcapture %}

{% include widgets/toggle-field-code.html toggle-name="toggle-dubois-plot-27" button-text="Show/hide R code for fig 11" toggle-text=text-capture footer="done!" %}

![fig 11: Du Bois's plate 25 rebuilt: spiral bars with length proportional to the assessed value](:famous-plots-ggplot2/dubois-plot-1.png)

*fig 11: Du Bois's plate 25 rebuilt: spiral bars with length proportional to the assessed value*

Almost everything here happens before ggplot2: `reframe()` (dplyr 1.1.0 or later) runs `spiral()` once per year and returns all its rows, and the `filter(s <= value * k)` cuts each spiral to its length. Then `geom_path()` with `group = year` draws the six bars. The `linewidth` is in points, not data units, so it has to be tuned to the figure size: here 4.6 fills most of the 0.55-unit gap at 7 × 8.2 inches. If you change the figure size, change the line width with it (or draw each bar as a polygon with an inner and outer edge, which scales with the data). `coord_equal()` keeps the circle round, and `clip = "off"` lets the labels sit outside the panel. Two device details: because `coord_equal()` fixes the aspect ratio, the plot does not fill the whole image, so the chunk sets the device background (`dev.args = list(bg = ...)`) to the same cream colour; and on macOS the default PNG device draws long thick paths in pieces with faint seams between them, which `type = "cairo"` avoids.

### Conclusion

Ordered by how far they go beyond the defaults, the ten plots walk through the grammar of graphics from one layer and a scale to geometry we compute ourselves. Most of the hard parts are not extra packages but choices in base ggplot2: the order of layers (Playfair, the COVID highlight, Nightingale, Minard), a scale transformation chosen so the picture is honest (log for growth, square root for area), a coordinate system (`coord_polar`, `coord_equal`), and data reshaped to the shape the plot needs (Anscombe, COVID). The rule of thumb I take from this: before looking for a package that makes a chart type, ask which geom draws its marks, which scale maps its values, and in what order the layers have to be drawn. Usually the answer is in ggplot2 already, and when it is not (the spiral), compute the coordinates and let `geom_path()` draw them.

| Rank | Plot | Key ggplot2 features | Layers |
|---:|:-------------------|:------------------------------------------|----:|
| 1 | Warming stripes (2018) | `geom_tile`, symmetric `scale_fill_distiller`, `theme_void` | 1 |
| 2 | Keeling curve (1958) | two `geom_line` layers, plotmath label, `patchwork::inset_element` | 4 |
| 3 | Anscombe's quartet (1973) | `pivot_longer(.value)`, `facet_wrap`, `geom_smooth(fullrange = TRUE)` | 2 |
| 4 | Galton's regression (1886) | `geom_count`, `stat_ellipse`, `geom_abline`, `coord_equal` | 6 |
| 5 | Playfair's wheat and wages (1821) | `geom_col` + `geom_area` + `geom_line`, `geom_rect` timeline, right axis | 5 |
| 6 | COVID-19 trajectories (2020) | `scale_y_log10`, computed guides, grey-then-colour layers, `geom_text_repel` | 6 |
| 7 | Nightingale's rose (1858) | `coord_polar`, `scale_y_sqrt`, a list of layers by size rank, facets | 3 |
| 8 | Snow's cholera map (1854) | grouped `geom_path`, `ggforce::geom_voronoi_segment`, `coord_fixed` | 5 |
| 9 | Minard's march (1869) | `geom_path(aes(linewidth))`, round line ends, `patchwork` stacking | 7 |
| 10 | Du Bois's furniture spiral (1900) | hand-computed Archimedean spirals, `reframe`, `geom_path`, `coord_equal` | 2 |

The layer count (counted from the plot objects above) is only a rough guide to difficulty: Minard's march (1869) has the most layers (7), and the COVID chart has 6, each of them simple, while the Du Bois plot has only 2 and still needed its geometry computed by hand.

### References:

- Anscombe FJ. 1973. Graphs in statistical analysis. *The American Statistician* 27(1):17–21. <https://doi.org/10.1080/00031305.1973.10478966>
- Battle-Baptiste W, Rusert B (eds). 2018. *W. E. B. Du Bois's Data Portraits: Visualizing Black America*. Princeton Architectural Press.
- Dong E, Du H, Gardner L. 2020. An interactive web-based dashboard to track COVID-19 in real time. *The Lancet Infectious Diseases* 20(5):533–534. <https://doi.org/10.1016/S1473-3099(20)30120-1>
- Du Bois data portraits challenge data, A. Starks: <https://github.com/ajstarks/dubois-data-portraits>
- Friendly M. 2002. Visions and re-visions of Charles Joseph Minard. *Journal of Educational and Behavioral Statistics* 27(1):31–51. <https://doi.org/10.3102/10769986027001031>
- Friendly M. 2008. The golden age of statistical graphics. *Statistical Science* 23(4):502–535. <https://doi.org/10.1214/08-STS268>
- Friendly M. HistData: Data Sets from the History of Statistics and Data Visualization. R package. <https://CRAN.R-project.org/package=HistData>
- Galton F. 1886. Regression towards mediocrity in hereditary stature. *Journal of the Anthropological Institute of Great Britain and Ireland* 15:246–263. <https://doi.org/10.2307/2841583>
- Hawkins E. 2018. Warming stripes. <https://showyourstripes.info>
- Keeling CD. 1960. The concentration and isotopic abundances of carbon dioxide in the atmosphere. *Tellus* 12(2):200–203. <https://doi.org/10.3402/tellusa.v12i2.9366>
- Lan X, Tans P, Thoning KW. Trends in globally-averaged CO2 determined from NOAA Global Monitoring Laboratory measurements (Mauna Loa monthly data). <https://gml.noaa.gov/ccgg/trends/>
- Matejka J, Fitzmaurice G. 2017. Same stats, different graphs. *Proceedings of CHI 2017*. <https://doi.org/10.1145/3025453.3025912>
- Morice CP et al. 2021. An updated assessment of near-surface temperature change from 1850: the HadCRUT5 data set. *Journal of Geophysical Research: Atmospheres* 126:e2019JD032361. <https://doi.org/10.1029/2019JD032361>
- Nightingale F. 1858. *Notes on Matters Affecting the Health, Efficiency, and Hospital Administration of the British Army*. London.
- Playfair W. 1821. *A Letter on Our Agricultural Distresses, Their Causes and Remedies*. London.
- Snow J. 1855. *On the Mode of Communication of Cholera*, 2nd edition. London: John Churchill.
- Tufte ER. 1983. *The Visual Display of Quantitative Information*. Graphics Press.
- Wickham H. 2010. A layered grammar of graphics. *Journal of Computational and Graphical Statistics* 19(1):3–28. <https://doi.org/10.1198/jcgs.2009.07098>
