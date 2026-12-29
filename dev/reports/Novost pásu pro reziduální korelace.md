# Pás pro reziduální korelace: nová kombinace známých částí

**Referenční pás pro seřazené největší absolutní reziduální korelace modelu SEM/CFA jsme v literatuře nenašli. Nová je ale jen kombinace a její přenos do SEM, žádná z hlavních složek nová není.** Pro SEM je jistota dost vysoká, pro literaturu mimo psychometrii střední. Nejbližší předchůdci jsou mimo SEM. Christensen, Makransky a Horton (2017) simulují nulové rozdělení největší reziduální korelace v Raschově modelu a jednou větou navrhují rozšíření na druhou největší ([Christensen et al. 2017](https://doi.org/10.1177/0146621616677520)). Byukusenge (2022) má bootstrapové hranice pro tři největší rezidua v jiné třídě modelů ([Byukusenge 2022](https://doi.org/10.3384/9789179292850)). Guo a Tang (2021) mají pro maximum obecnou teorii simulované reference, která zahrnuje odhad parametrů a nevyžaduje nový odhad modelu ([Guo & Tang 2021](https://doi.org/10.1093/biomet/asaa073)). Tvrzení typu „první test největší reziduální korelace“ by proto bylo nepravdivé. Kline (2024), Guo a Tang (2021), Hills (1969), Chen et al. (2013) a Sánchez et al. (2009) byli dodatečně přečteni v plném textu (Chen et al. jen klíčové části) a verdikt nemění. Největší slabinou článku ale nebude novost, nýbrž užitečnost: ve všech deseti chybně specifikovaných podmínkách vaší simulace měl samotný test největšího rezidua vyšší sílu než simultánní obálka.

Míra ověření je v textu označena takto: **PT** = plný text nebo jeho příslušná část, **V** = výňatek nebo sekundární citace, **A** = abstrakt, **D** = dokumentace nebo zdrojový kód. PT neznamená, že byla přečtena celá práce.

## Verdikt: v SEM bez nálezu, jednotlivé složky mají předchůdce

| Složka metody | Existuje už? | Nejbližší předchůdce |
|---|---|---|
| Seřazené absolutní reziduální korelace v grafu | ano | hopper plot, [Fife et al. 2023](https://doi.org/10.1037/met0000468) (PT); pro obyčejné korelace [Hills 1969](https://doi.org/10.1093/biomet/56.2.249) (PT) |
| Nulové rozdělení největší reziduální korelace | ano, v Raschově modelu | [Christensen et al. 2017](https://doi.org/10.1177/0146621616677520) (PT) |
| Hranice pro 1. až 3. největší reziduum | ano, v modelu GMANOVA-MANOVA | [Byukusenge 2022](https://doi.org/10.3384/9789179292850) (PT, odd. 3.5), [Byukusenge et al. 2022](https://doi.org/10.1007/978-3-031-13971-0_6) (PT) |
| Asymptotické rozdělení vektoru reziduí s robustní Γ | ano | [Maydeu-Olivares 2017](https://doi.org/10.1007/s11336-016-9552-7), [Maydeu-Olivares & Shi 2017](https://doi.org/10.1027/1614-2241/a000129) (PT) |
| Simulovaná reference pro rezidua SEM bez nového odhadu modelu | ano, pro kumulativní rezidua jednotlivých osob | [Sánchez et al. 2009](https://doi.org/10.1111/j.1541-0420.2008.01022.x) (PT), [Holst 2015](https://arxiv.org/pdf/1507.01173) (PT) |
| Globální obálka kolem seřazených reziduí | ano, v regresi | [Warton 2023](https://doi.org/10.1080/00031305.2022.2139294) (PT preprintu) |
| Vše dohromady pro seřazené reziduální korelace SEM | **nenalezeno** | – |

Závěr pro SEM se opírá o několik nezávislých kontrol. Prošli jsme názvy 294 prací, které citují dva klíčové články Maydeu-Olivarese, všech 10 dohledaných prací citujících Fifea et al. a 359 prací citujících literaturu o globálních obálkách. Literaturu o obálkách necituje žádná práce ze SEM, faktorové analýzy ani IRT. Že jsme nic nenašli, ovšem není důkaz neexistence: šlo o hledání podle klíčových slov a názvů a Google Scholar prohledán nebyl.

## Nejbližší předchůdci se liší vždy aspoň ve dvou vlastnostech

| Práce | Seřazená rezidua, všechna pořadí | Reference bez nového odhadu modelu | Bodová mez | Simultánní mez nebo kontrola familywise chyby | Modely a data | Ověření |
|---|---|---|---|---|---|---|
| **Posuzovaná metoda** | ano (výchozí nastavení: 15 největších) | ano, výběry z N(0, QΓQ′/n) | ano, pro každé pořadí | ano, jednostranná obálka ERL a společná p-hodnota | SEM/CFA; data spojitá, ordinální, smíšená, neúplná | kód a simulace v repozitáři |
| [Fife et al. 2023](https://doi.org/10.1037/met0000468) | ano (původ hopper plotu) | ne, žádná reference | ne | ne | modely latentních proměnných | PT rukopisu |
| [Maydeu-Olivares 2017](https://doi.org/10.1007/s11336-016-9552-7) | zčásti: doporučuje uvést šest největších | asymptotické SE, bez výběrů | z testy a CI pro jednotlivá rezidua | doporučuje např. Bonferroniho korekci | SEM | PT |
| [Maydeu-Olivares & Shi 2017](https://doi.org/10.1027/1614-2241/a000129) | zčásti: prohlédnout největší | asymptotické SE (NT a ADF), bez výběrů | z testy a CI pro jednotlivá rezidua | Bonferroni v příkladu (0,05/28), zmiňuje Benjamini-Hochberga | SEM, spojitá data | PT |
| [Christensen et al. 2017](https://doi.org/10.1177/0146621616677520) | jen maximum; druhá největší jen navržena | ne, parametrický bootstrap s novým odhadem | percentily pro maximum a pro dvojice položek | ano pro maximum (globální test) | Raschův model, Q3 | PT |
| [Debelak & Koller 2020](https://doi.org/10.1177/0146621619835501) | ano, ale p-hodnoty všech dvojic v Q-Q grafu | ano, jiným způsobem (MCMC matice s pevnými okraji) | ano, čárkovaný pás | v grafu ne; Holmova korekce pro vybrané dvojice | dichotomický Raschův model, úplná data | PT |
| [Byukusenge 2022](https://doi.org/10.3384/9789179292850) | 1. až 3. největší prvek v absolutní hodnotě | parametrický bootstrap (10 000 výběrů); projekce z původních dat se v něm podle rov. 9 kapitoly nepřepočítává | ano, 95% a 99% kvantil pro každé pořadí | ne, kvantily jsou marginální | GMANOVA-MANOVA, rezidua struktury průměrů | PT, odd. 3.5 |
| [easyRasch2](https://cran.r-project.org/web/packages/easyRasch2/refman/easyRasch2.html) (1.5.0, prosinec 2026) | dvojice řazené podle odchylky, reference pro dvojici, ne pro pořadí | ne, bootstrap s novým odhadem | ano, pro každou dvojici | ano, Westfall-Young step-down | Raschův model a PCM, Q3 | D |
| [TAM](https://raw.githubusercontent.com/alexanderrobitzsch/TAM/master/R/tam.modelfit.R) / [CDM](https://raw.githubusercontent.com/alexanderrobitzsch/CDM/master/R/modelfit.cor.R) | jen maximum | ano, analyticky: SE = 1/√(n−3) | p-hodnota pro každou dvojici | ano, Holm | IRT, modely kognitivní diagnostiky | D (kód) |
| [Guo & Tang 2021](https://doi.org/10.1093/biomet/asaa073) | jen maximum | ano, multiplier bootstrap upravený o chybu odhadu parametrů | ne | ano pro maximum (globální test) | kovariance chyb aditivního modelu a faktorového modelu odhadnutého hlavními komponentami, vysoká dimenze; SEM ani CFA nezmiňují | PT |
| [Hills 1969](https://doi.org/10.1093/biomet/56.2.249) | ano, half-normal graf korelací | normální reference (přímka), závislost korelací se zanedbává | ne | ne | obyčejné korelace, žádný model | PT |
| [McNeish 2025](https://doi.org/10.1080/10705511.2025.2473342) | ne | analytické (Opdykeovo) rozdělení, n do něj nevstupuje | percentily pro jednotlivé prvky (přibližná shoda) | ne; opakuje radu použít Bonferroniho | SEM, proměnné brané jako spojité | PT preprintu, části |
| [Ludlow 1986](https://doi.org/10.1177/014662168601000301) | ano, ale rezidua jednotlivých odpovědí v Q-Q grafu | ne, tři simulované soubory s novým odhadem | ne | ne | Raschův model s ratingovou škálou | PT |
| [Levy et al. 2009](https://doi.org/10.1177/0146621608329504) | ne, každá dvojice zvlášť | bayesovská (posterior predictive), 500 výběrů | p-hodnota pro každou dvojici | ne, mnohonásobné testování neřeší | 2PL IRT; Q3, reziduální kovariance aj. | PT |

Za zmínku v článku stojí i Chen, de la Torre a Zhang (2013), na které se odvolává postup v CDM a TAM. Největší z-skór reziduální korelace srovnávají s Bonferroniho hranicí a SE je 1/√(N−3), tedy bez vlivu odhadu parametrů. Test byl v jejich simulaci konzervativní: správný model zamítl nejvýš v 1 % případů při hladině 5 % ([Chen et al. 2013](https://doi.org/10.1111/j.1745-3984.2012.00185.x), PT, s. 127–133). Shi, Maydeu-Olivares a DiStefano (2018) navrhují orientační hodnoty pro největší standardizované reziduum (0,10 a 0,15). Výslovně ale uvádějí, že jde o populační hodnoty, ne o hranice pro výběr ([rukopis](https://par.nsf.gov/servlets/purl/10099156), PT, s. 2 a 28–30).

Nejsilnější věcný argument pro nový postup dává srovnání s Debelakem a Kollerem a s CDM. Pás v Q-Q grafu z balíčku car nepočítá se závislostí mezi dvojicemi položek a SE v CDM závisí jen na n. Výběry z N(0, QΓQ′/n) zahrnují závislost reziduí i odhad parametrů. *(Úsudek z kódu a dokumentace, autoři to takto neformulují.)*

### Co říkají autoři předchozích prací o více pořadích

Byukusenge et al. (2022, s. 130) sami upozorňují, že by bylo nepříjemné, kdyby hranici překročilo jen druhé největší reziduum, a největší ne. Jejich hranice jsou pro každé pořadí zvlášť. Simultánní pás s jedním společným rozhodnutím tento problém řeší, takže je to vhodná motivace v úvodu článku.

Buja a Eyuboglu (1992, s. 510) naopak připomínají, že v paralelní analýze je závěr od druhého pořadí dál jen kvazi-inferenční: po potvrzení první složky už úplná nezávislost není zajímavou nulovou hypotézou. Společný pás ani test nemají. Pro článek z toho plyne formulace, kterou je třeba dodržet: pás testuje celý model najednou a nižší pořadí nejsou samostatné testy dalších chyb. *(Přenos na reziduální korelace je úsudek.)*

### Vztah ke Guo a Tangovi

Jejich statistika je největší absolutní rozdíl mezi výběrovou kovariancí (nebo korelací) a strukturou s odhadnutými parametry. Simulace odečítá vliv odhadu parametrů v prvním řádu (rov. 11–15, s. 343–346; samotný člen je v rov. 13, s. 344). Když se za strukturu dosadí Σ(θ) modelu CFA, mají jejich simulované hodnoty stejnou kovarianci jako výběry z N(0, QΓQ′/n) s Γ bez předpokladu normality. *(Úsudek z rovnic, autoři CFA ani SEM nezmiňují.)* Reference pro první pořadí je tedy zvláštní případ známé myšlenky. Nové zůstávají další pořadí, pás a společná p-hodnota, ordinální, smíšená a neúplná data a zavedení do SEM. V článku je proto nutné Guo a Tanga citovat u popisu metody, ne jen v úvodu.

### Kde se podklady rozcházely

**Debelak a Koller citujte jako 2020.** Online vyšli v roce 2019, tištěné číslo je *Applied Psychological Measurement*, 44(2), 103–117. Stejně tak platí ročník čísla u Christensena et al. (online 2016, číslo 2017), Guo a Tanga (2020/2021) a Wartona (2022/2023).

**TAM počítá obojí.** `MADaQ3` je průměr |aQ3|. `maxaQ3` je |aQ3| dvojice s nejmenší p-hodnotou. Protože kód používá pro všechny dvojice stejné N, jde zároveň o maximum |aQ3|. Přiřazená p-hodnota je nejmenší p-hodnota po Holmově korekci ([zdrojový kód](https://raw.githubusercontent.com/alexanderrobitzsch/TAM/master/R/tam.modelfit.R), D).

**V CDM pozor na p-hodnotu.** Pro `fcor` se počítá jako `1 - pnorm(abs(z))`, tedy bez zdvojnásobení ([zdrojový kód](https://raw.githubusercontent.com/alexanderrobitzsch/CDM/master/R/modelfit.cor.R), D). Pro oboustranný test je to polovina obvyklé hodnoty. Pokud s CDM budete srovnávat, je to potřeba ošetřit.

## Tvrdit lze přenos a rozšíření, ne prvenství myšlenky

| Lze tvrdit | Netvrdit |
|---|---|
| Podle našich znalostí dosud nebyl navržen referenční pás pro seřazené absolutní reziduální korelace modelu SEM. | „První referenční rozdělení“ nebo „první test“ největší reziduální korelace (Christensen et al.; TAM; CDM). |
| Reference se rozšiřuje z maxima na další pořadí a je simultánní. Rozšíření na druhou největší hodnotu navrhli Christensen et al. | Že rozšíření na další pořadí dosud nikoho nenapadlo. |
| Reference nevyžaduje nový odhad modelu a v simulaci byla stejně přesná jako centrovaný bootstrap s novým odhadem. | „První simulovaná reference pro rezidua SEM bez nového odhadu“ (Sánchez et al.; balíček gof) ani „nový způsob simulace maxima s odhadnutými parametry“ (Guo a Tang). |
| Pás ukazuje, jak velká by byla největší rezidua u správného modelu. | „Pro rezidua v SEM neexistují doporučení k mnohonásobnému testování“ (Maydeu-Olivares; Maydeu-Olivares & Shi; i Kline 2024, s. 1298). |
| Kovarianční matice reziduí je implementována i pro smíšené indikátory a více skupin; SE souhlasí s lavaanem. | Že hladina testu je ověřena pro všechny typy dat (viz níže). |
| Použili jsme existující obálku ERL (Myllymäki et al.; GET). | „Nový typ simultánního pásu“ nebo „první pás pro seřazené statistiky“. |

U typů dat je potřeba odlišit implementaci od důkazu. Standardní chyby se shodují s `lavResiduals()` u 17 typů modelů s největším rozdílem 1,7e-14 (`dev/decisions.md`, bod 22). Hladina testu je však simulována jen pro třífaktorové modely s jednou skupinou: pro úplná spojitá a ordinální data a pro neúplná spojitá data s 9 indikátory (`dev/simulations/hopper-reference/README.md`). **Pro smíšené indikátory, více skupin a neúplná ordinální data hladina ověřena není.**

Navržená formulace přínosu:

> To our knowledge, no reference band has been proposed for the ordered absolute residual correlations of a fitted structural equation model. Extending simulated critical values for the largest residual correlation in Rasch models (Christensen et al., 2017) and hopper plots (Fife et al., 2023), we draw residual vectors from their asymptotic distribution with a distribution-robust covariance matrix, without refitting the model, and provide rank-wise medians and pointwise limits together with a simultaneous one-sided global envelope and its joint p-value.

Jako motivace se hodí i sama práce Fifea et al. V úvodu píší, že není jasné, kdy nenulovou reziduální korelaci považovat za smysluplnou („meaningful“). Zmiňují pevnou hranici i testy s korekcí p-hodnot, ale vlastní pás ani test nenabízejí ([Fife et al. 2023](https://doi.org/10.1037/met0000468), s. 1457, PT; v [preprintu](https://doi.org/10.31234/osf.io/qm7kj) s. 3).

## Recenzenti se nejspíš zeptají, co přidává obálka oproti maximu

Námitky v tabulce jsou **úsudek**, ne zjištění z literatury. Čísla pocházejí z výsledků v repozitáři (`dev/simulations/hopper-reference/`).

| Pravděpodobná námitka | Co na ni odpoví | Stav |
|---|---|---|
| **Proč obálka, a ne jen test největšího rezidua?** | Srovnání síly při jedné velké a při několika středních odchylkách (vynechaný faktor, více křížových nábojů, metodový efekt). | **Chybí a je nejdůležitější.** Dosud je jen jedna vynechaná kovariance 0,10 a v ní maximum vítězí. |
| Co přidává pás oproti Bonferroniho nebo Holmově korekci z testů? | Síla a hladina na stejných datech; vysvětlit, že z testy řadí dvojice jinak než velikost rezidua. | Chybí. |
| Proč ne test přesné shody pomocí SRMR/CRMR nebo χ²? | Stejná simulace s těmito testy; ukázat, kdy lokální pohled odhalí víc. | Chybí. |
| Je asymptotika horší než bootstrap s novým odhadem? | Hladina testu maxima při těžkých koncích: robustní reference 0,030–0,052, centrovaný bootstrap 0,026–0,054, parametrický bootstrap 0,656–0,692. | Hotovo pro 9 indikátorů. |
| Drží hladina ve velkých modelech a při nenormalitě? | Přiznat konzervativnost: při 30 indikátorech a nenormálních datech 0,000–0,027, horní mez pro největší reziduum o 6–27 % výš. | Změřeno, příčina neznámá. |
| Platí to pro smíšená data, více skupin a neúplná ordinální data? | Doplnit aspoň po jedné buňce, nebo tvrzení zúžit. | Chybí. |
| SE předpokládají, že testovaný model platí. Není to kruh? (McNeish, PT preprintu) | Vysvětlit, že jde o nulovou hypotézu testu přesné shody: pás ukazuje, co by dal správný model. | Stačí text. |
| Odhadnuté parametry kazí hladinu obálek (varuje i GET). | Q zahrnuje odhad parametrů do prvního řádu; zbytek musí ukázat simulace hladiny. | Většinou hotovo. |
| Pás neukáže, která dvojice je vadná; easyRasch2 to umí. | Tabulka s dvojicemi a jejich pořadím; jasně říct, že společná p-hodnota netestuje jednotlivé dvojice. | Dvojice jsou ve výstupu, stačí text. |
| Test přesné shody při velkém n zamítne i nepodstatnou odchylku. | Ukázat pás spolu s čarou 0,10 a oddělit významnost od velikosti. | Možnost `cutoff` existuje. |

První řádek si žádá pozornost před psaním článku. Test největšího rezidua měl vyšší sílu než jednostranná obálka **ve všech deseti chybně specifikovaných podmínkách**: 0,461 proti 0,339 u 9 normálních indikátorů a 0,193 proti 0,140 u 30 (`results_extended/summary.csv`, sloupce `rej_rank1` a `rej_one`). Rozdíl nezpůsobuje jen odlišná hladina. Ve všech deseti podmínkách přetrvává i u „ideálních“ verzí obou testů, které hladinu vyrovnávají (sloupce `ideal_rank1` a `ideal_one`, např. 0,463 proti 0,334).

Pro jednu izolovanou chybu je takový výsledek očekávatelný. Obhajoba obálky proto stojí na dvou věcech: na síle při rozptýlené chybě, kterou je teprve třeba prokázat, a na tom, že graf ukáže celý tvar křivky. Pokud se výhoda při rozptýlené chybě nepotvrdí, bylo by poctivější nabídnout jako hlavní test maximum a obálku představit jako zobrazení.

Dvě práce jsou dobré varování. Mozaikový permutační test ukazuje, že naivní bootstrap reziduí faktorového modelu může mít podíl falešně pozitivních výsledků blízko 100 %, když počet proměnných není malý vůči počtu pozorování ([Spector et al. 2024](https://arxiv.org/pdf/2404.15017), PT). Nason a DeMars (2025) našli znatelné zkreslení odhadů i u hodnot Q3 pod obvyklou hranicí 0,2 ([DOI](https://doi.org/10.1111/jedm.12432), A). „Uvnitř pásu“ tedy znamená slučitelné se správným modelem, ne neškodné.

## Literatura k článku: 11 prací je klíčových

Všechna DOI v tabulkách ověřil nástroj Scite: záznam existuje, název souhlasí a u žádné práce nehlásí stažení. Všechny práce z tabulek jsou od 23. 12. 2026 uložené v `sources/` a popsané v `dev/sources.md`. Sloupec Přístup zachycuje stav při rešerši; údaj „podle Scite“ znamená, že přístup nebyl vyzkoušen.

### A. Klíčové práce

| Práce | K čemu | Přístup | Soubor |
|---|---|---|---|
| Christensen, K. B., Makransky, G., & Horton, M. (2017). Critical values for Yen's Q3: Identification of local dependence in the Rasch model using residual correlations. *Applied Psychological Measurement*, 41(3), 178–194. [10.1177/0146621616677520](https://doi.org/10.1177/0146621616677520) | Článek: hlavní předchůdce. Dokumentace `resid_reference()`, `hopper_plot()` | otevřený ([PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC5978551/)) | `christensen_2017_critical_values_yen_q3.pdf` |
| Kline, R. B. (2024). How to evaluate local fit (residuals) in large structural equation models. *International Journal of Psychology*, 59(6), 1293–1306. [10.1002/ijop.13252](https://doi.org/10.1002/ijop.13252) | Článek: účelem nejblíž; doporučuje testy jednotlivých reziduí s korekcí a hranici 0,10, referenci pro největší rezidua nemá. `resid_cor()`, `resid_qq()`, `hopper_plot()` | otevřený podle Scite (hybrid); automatické stažení vrátilo chybu 403, zkuste prohlížeč | `kline_2024_local_fit_large_sem.pdf` |
| Fife, D. A., Brunwasser, S. M., & Merkle, E. C. (2023). Seeing the impossible: Visualizing latent variable models with flexplavaan. *Psychological Methods*, 28(6), 1456–1477. [10.1037/met0000468](https://doi.org/10.1037/met0000468) | Vydaná verze k rukopisu `fife_nd_…`; správná citace a strany. `hopper_plot()`, `item_plot()` | vydaná verze: nezjištěno; [preprint](https://doi.org/10.31234/osf.io/qm7kj) otevřený | `fife_2023_visualizing_latent_variable_models.pdf` |
| Hills, M. (1969). On looking at large correlation matrices. *Biometrika*, 56(2), 249–253. [10.1093/biomet/56.2.249](https://doi.org/10.1093/biomet/56.2.249) | Článek: nejstarší nalezený graf seřazených korelací. `hopper_plot()` | placený (podle Scite) | `hills_1969_large_correlation_matrices.pdf` |
| Guo, X., & Tang, C. Y. (2021). Specification tests for covariance structures in high-dimensional statistical models. *Biometrika*, 108(2), 335–351. [10.1093/biomet/asaa073](https://doi.org/10.1093/biomet/asaa073) | Článek: test maxima s odhadnutými parametry, nejbližší teoretický předchůdce. `resid_reference()` | placený (podle Scite) | `guo_2021_specification_tests_covariance_structures.pdf` |
| Debelak, R., & Koller, I. (2020). Testing the local independence assumption of the Rasch model with Q3-based nonparametric model tests. *Applied Psychological Measurement*, 44(2), 103–117. [10.1177/0146621619835501](https://doi.org/10.1177/0146621619835501) | Článek: Q-Q graf dvojic položek s pásem. `resid_qq()` | otevřený ([PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC7003184/)) | `debelak_2020_local_independence_q3_tests.pdf` |
| Byukusenge, B. (2022). *Residual analysis in the GMANOVA-MANOVA model* [disertace, Linköping University]. [10.3384/9789179292850](https://doi.org/10.3384/9789179292850) | Článek: hranice pro tři největší rezidua (odd. 3.5). `resid_reference()` | otevřený | `byukusenge_2022_residual_analysis_gmanova_manova.pdf` |
| McNeish, D. (2025). Less heuristic approximate local fit evaluation in structural equation models. *Structural Equation Modeling*, 32(4), 590–605. [10.1080/10705511.2025.2473342](https://doi.org/10.1080/10705511.2025.2473342) | Článek: nejbližší současná práce v SEM, námitka kruhovosti. `hopper_plot(cutoff = )` | [preprint](https://doi.org/10.31234/osf.io/v4xsu) otevřený | `mcneish_2025_approximate_local_fit.pdf` |
| Chen, J., de la Torre, J., & Zhang, Z. (2013). Relative and absolute fit evaluation in cognitive diagnosis modeling. *Journal of Educational Measurement*, 50(2), 123–140. [10.1111/j.1745-3984.2012.00185.x](https://doi.org/10.1111/j.1745-3984.2012.00185.x) | Článek: test největšího rezidua korelace, základ pro CDM a TAM. `resid_reference()` | placený (podle Scite) | `chen_2013_fit_evaluation_cognitive_diagnosis.pdf` |
| Shi, D., Maydeu-Olivares, A., & DiStefano, C. (2018). The relationship between the standardized root mean square residual and model misspecification in factor analysis models. *Multivariate Behavioral Research*, 53(5), 676–694. [10.1080/00273171.2018.1476221](https://doi.org/10.1080/00273171.2018.1476221) | Článek: orientační hodnoty pro největší reziduum. `hopper_plot(cutoff = )`, `resid_cor()` | [přijatý rukopis](https://par.nsf.gov/servlets/purl/10099156) otevřený | `shi_2018_srmr_model_misspecification.pdf` |
| Warton, D. I. (2023). Global simulation envelopes for diagnostic plots in regression models. *The American Statistician*, 77(4), 425–431. [10.1080/00031305.2022.2139294](https://doi.org/10.1080/00031305.2022.2139294) | Článek: globální obálka seřazených reziduí v regresi. `resid_qq()`, `hopper_plot()` | [arXiv](https://arxiv.org/abs/2208.01811) otevřený | `warton_2023_global_simulation_envelopes.pdf` |

### B. Citovat, užitečné

| Práce | K čemu | Přístup | Soubor |
|---|---|---|---|
| Sánchez, B. N., Houseman, E. A., & Ryan, L. M. (2009). Residual-based diagnostics for structural equation models. *Biometrics*, 65(1), 104–115. [10.1111/j.1541-0420.2008.01022.x](https://doi.org/10.1111/j.1541-0420.2008.01022.x) | Článek: simulovaná reference pro rezidua SEM. `resid_reference()`, `item_plot()` | otevřený podle Scite; pokus o čtení vrátil 403 | `sanchez_2009_residual_diagnostics_sem.pdf` |
| Lin, D. Y., Wei, L. J., & Ying, Z. (2002). Model-checking techniques based on cumulative residuals. *Biometrics*, 58(1), 1–12. [10.1111/j.0006-341x.2002.00001.x](https://doi.org/10.1111/j.0006-341x.2002.00001.x) | Článek: princip výběrů bez nového odhadu s korekcí na odhadnuté parametry (rov. 2.6). Přečteno: rezidua osob v regresi, několik simulovaných křivek a p-hodnota maxima, žádný pás. `resid_reference()` | placený (podle Scite) | `lin_2002_cumulative_residuals.pdf` |
| Holst, K. K. (2015). *Model diagnostics based on cumulative residuals: The R-package gof*. arXiv. [10.48550/arxiv.1507.01173](https://doi.org/10.48550/arxiv.1507.01173) | Článek: totéž včetně SEM a pásu. `resid_reference()` | otevřený | `holst_2015_cumulative_residuals_gof.pdf` |
| Chernozhukov, V., Chetverikov, D., & Kato, K. (2013). Gaussian approximations and multiplier bootstrap for maxima of sums of high-dimensional random vectors. *The Annals of Statistics*, 41(6), 2786–2819. [10.1214/13-aos1161](https://doi.org/10.1214/13-aos1161) | Článek: teorie pro první pořadí. `resid_reference()` | otevřený podle Scite | `chernozhukov_2013_gaussian_approximations_maxima.pdf` |
| Liu, Y., & Maydeu-Olivares, A. (2013). Local dependence diagnostics in IRT modeling of binary data. *Educational and Psychological Measurement*, 73(2), 254–274. [10.1177/0013164412453841](https://doi.org/10.1177/0013164412453841) | Článek: společné rozdělení bivariačních reziduí v IRT. `resid_cor()` | [autorské PDF](https://www.ub.edu/gdne/documents/local_dependence_epm12.pdf) otevřené | `liu_2013_local_dependence_diagnostics_irt.pdf` |
| Maydeu-Olivares, A., & Liu, Y. (2015). Item diagnostics in multivariate discrete data. *Psychological Methods*, 20(2), 276–292. [10.1037/a0039015](https://doi.org/10.1037/a0039015) | Článek: rady k mnohonásobnému testování u diskrétních dat. Přečteno: nejprve celkový test, pak z pro dvojice s Bonferroniho nebo lépe Benjaminiho–Hochbergovou korekcí (s. 280 a 284); referenci pro největší rezidua nemají. `resid_cor()` | placený (podle Scite) | `maydeu_olivares_2015_item_diagnostics_discrete_data.pdf` |
| Horn, J. L. (1965). A rationale and test for the number of factors in factor analysis. *Psychometrika*, 30(2), 179–185. [10.1007/bf02289447](https://doi.org/10.1007/bf02289447) | Článek a `hopper_plot()`: srozumitelná analogie, paralelní analýza | placený (podle Scite) | `horn_1965_number_of_factors.pdf` |
| Yen, W. M. (1984). Effects of local item dependence on the fit and equating performance of the three-parameter logistic model. *Applied Psychological Measurement*, 8(2), 125–145. [10.1177/014662168400800201](https://doi.org/10.1177/014662168400800201) | Článek: původ Q3, rozdíl proti reziduím v SEM. `resid_cor()` | otevřený podle Scite | `yen_1984_local_item_dependence.pdf` |
| Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in general parametric models. *Biometrical Journal*, 50(3), 346–363. [10.1002/bimj.200810425](https://doi.org/10.1002/bimj.200810425) | Článek: metoda max-T jako srovnání. `resid_reference()` | otevřený podle Scite | `hothorn_2008_simultaneous_inference.pdf` |
| Thoemmes, F., Rosseel, Y., & Textor, J. (2018). Local fit evaluation of structural equation models using graphical criteria. *Psychological Methods*, 23(1), 27–41. [10.1037/met0000147](https://doi.org/10.1037/met0000147) | Článek: lokální shoda s korekcí pro více testů. `resid_cor()` | otevřený podle Scite | `thoemmes_2018_local_fit_graphical_criteria.pdf` |
| Nason, K., & DeMars, C. E. (2025). Another look at Yen's Q3: Is .2 an appropriate cut-off? *Journal of Educational Measurement*, 62(2), 345–359. [10.1111/jedm.12432](https://doi.org/10.1111/jedm.12432) | „Uvnitř pásu“ není „neškodné“. `resid_reference()` | otevřený podle Scite (hybrid) | `nason_2025_yen_q3_cutoff.pdf` |
| Sung, Y., Han, Y., & Liu, Y. (2025). A new fit assessment framework for common factor models using generalized residuals. *Psychometrika*, 90(4), 1419–1444. [10.1017/psy.2025.10037](https://doi.org/10.1017/psy.2025.10037) | `item_plot()`, `item_data()`: rezidua podél latentní proměnné s bodovými pásy | otevřený ([arXiv](https://arxiv.org/pdf/2405.15204)) | `sung_2025_generalized_residuals_factor_models.pdf` |
| Haberman, S. J., & Sinharay, S. (2013). Generalized residuals for general models for contingency tables with application to item response theory. *JASA*, 108(504), 1435–1444. [10.1080/01621459.2013.835660](https://doi.org/10.1080/01621459.2013.835660) | `item_plot()`: základ předchozí práce pro IRT | placený (podle Scite) | `haberman_2013_generalized_residuals_irt.pdf` |
| Weine, E., McPeek, M. S., & Abney, M. (2023). Application of equal local levels to improve Q-Q plot testing bands with R package qqconf. *Journal of Statistical Software*, 106(10). [10.18637/jss.v106.i10](https://doi.org/10.18637/jss.v106.i10) | `resid_qq()`: simultánní pásy pro Q-Q graf | otevřený | `weine_2023_qqconf_testing_bands.pdf` |
| Spector, A., Barber, R. F., Hastie, T., Kahn, R. N., & Candès, E. (2024). *The mosaic permutation test: An exact and nonparametric goodness-of-fit test for factor models*. arXiv. [10.48550/arxiv.2404.15017](https://doi.org/10.48550/arxiv.2404.15017) | Článek: varování před bootstrapem reziduí při velkém p. `resid_reference()` | otevřený | `spector_2024_mosaic_permutation_test.pdf` |
| Kyriazos, T. A., & Poga, M. L. (2026). Beyond fit indices: A standards-informed multi-criterion appraisal framework for reflective measurement models in CFA and SEM. *Measurement: Interdisciplinary Research and Perspectives*, online. [10.1080/15366367.2026.2768924](https://doi.org/10.1080/15366367.2026.2768924) | Kontrola překryvu: přečteno, nic podobného nenavrhuje | placený (podle Scite) | `kyriazos_2026_beyond_fit_indices.pdf` |
| Black, R. A. (2026). When fit is not enough: Item design, local dependence, and underdetermination in measurement-model validation. *Measurement: Interdisciplinary Research and Perspectives*, online. [10.1080/15366367.2026.2705323](https://doi.org/10.1080/15366367.2026.2705323) | Kontrola překryvu: přečteno, nic podobného nenavrhuje | placený (podle Scite) | `black_2026_when_fit_is_not_enough.pdf` |

### C. Volitelné

| Práce | K čemu | Přístup | Soubor |
|---|---|---|---|
| Atkinson, A. C. (1981). Two graphical displays for outlying and influential observations in regression. *Biometrika*, 68(1), 13–20. [10.1093/biomet/68.1.13](https://doi.org/10.1093/biomet/68.1.13) | Původ simulované obálky half-normal grafu. `hopper_plot()`, `resid_qq()` | placený (podle Scite) | `atkinson_1981_two_graphical_displays.pdf` |
| Moral, R. A., Hinde, J., & Demétrio, C. G. B. (2017). Half-normal plots and overdispersed models in R: The hnp package. *Journal of Statistical Software*, 81(10). [10.18637/jss.v081.i10](https://doi.org/10.18637/jss.v081.i10) | Bodové obálky s novým odhadem. `hopper_plot()` | otevřený | `moral_2017_half_normal_plots_hnp.pdf` |
| Heiny, J., Mikosch, T., & Yslas, J. (2021). Point process convergence for the off-diagonal entries of sample covariance matrices. *The Annals of Applied Probability*, 31(2), 538–560. [10.1214/20-aap1597](https://doi.org/10.1214/20-aap1597) | Článek: společné rozdělení k největších korelací při nezávislosti | otevřený ([arXiv](https://ar5iv.arxiv.org/html/2002.07771)) | `heiny_2021_off_diagonal_entries.pdf` |
| Leung, D., & Drton, M. (2018). *Algebraic tests of general Gaussian latent tree models*. arXiv. [10.48550/arxiv.1810.11526](https://doi.org/10.48550/arxiv.1810.11526) | Článek: test maxima tetrád i pro jednofaktorový model | otevřený | `leung_2018_gaussian_latent_tree_tests.pdf` |
| Byukusenge, B., von Rosen, D., & Singull, M. (2022). On the identification of extreme elements in a residual for the GMANOVA-MANOVA model. V *Innovations in Multivariate Statistical Modeling* (s. 119–135). Springer. [10.1007/978-3-031-13971-0_6](https://doi.org/10.1007/978-3-031-13971-0_6) | Vydaná kapitola k disertaci výše | placený (podle Scite) | `bekker_2022_innovations_multivariate_statistical_modeling.pdf` (celá kniha, kapitola s. 119–135) |
| Buja, A., & Eyuboglu, N. (1992). Remarks on parallel analysis. *Multivariate Behavioral Research*, 27(4), 509–540. [10.1207/s15327906mbr2704_2](https://doi.org/10.1207/s15327906mbr2704_2) | Článek: rozbor paralelní analýzy | placený (podle Scite) | `buja_1992_remarks_parallel_analysis.pdf` |
| Buja, A., Cook, D., Hofmann, H., Lawrence, M., Lee, E.-K., Swayne, D. F., & Wickham, H. (2009). Statistical inference for exploratory data analysis and model diagnostics. *Phil. Trans. R. Soc. A*, 367(1906), 4361–4383. [10.1098/rsta.2009.0120](https://doi.org/10.1098/rsta.2009.0120) | Obecné zdůvodnění inference z grafů. `hopper_plot()`, `item_plot()` | otevřený podle Scite | `buja_2009_inference_model_diagnostics.pdf` |
| Levy, R., Mislevy, R. J., & Sinharay, S. (2009). Posterior predictive model checking for multidimensionality in item response theory. *Applied Psychological Measurement*, 33(7), 519–537. [10.1177/0146621608329504](https://doi.org/10.1177/0146621608329504) | Článek: bayesovská reference pro dvojice položek | placený (podle Scite) | `levy_2009_ppmc_multidimensionality.pdf` |
| Ludlow, L. H. (1986). Graphical analysis of item response theory residuals. *Applied Psychological Measurement*, 10(3), 217–229. [10.1177/014662168601000301](https://doi.org/10.1177/014662168601000301) | Raný graf reziduí proti simulovaným. `item_plot()` | placený (podle Scite) | `ludlow_1986_graphical_analysis_irt_residuals.pdf` |
| Bollen, K. A., & Arminger, G. (1991). Observational residuals in factor analysis and structural equation models. *Sociological Methodology*, 21, 235 a násl. [10.2307/270937](https://doi.org/10.2307/270937) | Ověřeno: jen rezidua osob. Citaci u grafů reziduálních kovariancí od Fifea et al. (s. 1458) nepřebírejte. `augment()` | placený (podle Scite) | `bollen_1991_observational_residuals.pdf` |
| Meyer, C. T. (2025). *Characterizing unsystematic dispersion of misfit in structural equation models* [disertace, University of Maryland]. [10.13016/zzdm-gbc5](https://doi.org/10.13016/zzdm-gbc5) | Článek: rozptýlená, nebo soustředěná chyba modelu, vhodné pro návrh simulace | otevřený | `meyer_2025_dispersion_misfit_sem.pdf` |
| McNeish, D., & Wolf, M. G. (2023). Dynamic fit index cutoffs for confirmatory factor analysis models. *Psychological Methods*, 28(1), 61–88. [10.1037/met0000425](https://doi.org/10.1037/met0000425) | Článek: simulované hranice pro globální indexy | otevřený podle Scite | `mcneish_2023_dynamic_fit_index_cutoffs.pdf` |
| Smith, C. E., & Cribbie, R. A. (2013). Multiplicity control in structural equation modeling: Incorporating parameter dependencies. *Structural Equation Modeling*, 20(1), 79–85. [10.1080/10705511.2013.742385](https://doi.org/10.1080/10705511.2013.742385) | Článek: Bonferroni je při závislých testech konzervativní (týká se parametrů) | otevřený podle Scite | `smith_2013_multiplicity_control_sem.pdf` |

**Bez DOI** stojí za zvážení rukopis Buja a Rolke (bez data, často citovaný jako 2006) o kalibraci simultánních pásů ([PDF](https://faculty.wharton.upenn.edu/wp-content/uploads/2012/05/Paper-sim.pdf), A) a krátký text Raîche (2005) s percentily pro jednotlivá pořadí vlastních čísel reziduí ([Rasch Measurement Transactions](https://rasch.org/rmt/rmt191h.htm), PT). Hu a Bentler (1995) se v literatuře uvádějí jako zdroj hranice 0,10 pro největší reziduum. Známe je jen z citace u McNeishe, kapitolu proto dohledejte.

**Software** (citovat balíčky, ne ukládat do `sources/`):

| Software | Proč ho zmínit |
|---|---|
| [easyRasch2](https://cran.r-project.org/web/packages/easyRasch2/index.html), [RASCHplot](https://github.com/ERRTG/RASCHplot) | simulované hranice pro Q3; easyRasch2 se rychle vyvíjí, před odesláním zkontrolujte znovu |
| [TAM](https://cran.r-project.org/web/packages/TAM/refman/TAM.html), [CDM](https://rdrr.io/cran/CDM/man/modelfit.cor.html) | Holmova p-hodnota pro největší reziduum |
| [mirt](https://cran.r-project.org/package=mirt), [GDINA](https://cran.r-project.org/web/packages/GDINA/refman/GDINA.html) | testy dvojic s volitelnou korekcí |
| [blavaan](https://cran.r-project.org/web/packages/blavaan/refman/blavaan.html) | `ppmc()` přijme vlastní funkci, takže bayesovskou obdobu lze doprogramovat (úsudek) |
| [psych](https://cran.r-project.org/package=psych), [lavaan](https://cran.r-project.org/package=lavaan), [EQS](https://academicweb.nd.edu/~kyuan/courses/sem/EQS-Manual6.pdf) | seznam největších reziduí nebo jejich Q-Q graf, bez pásu |
| [ecostats](https://doi.org/10.1080/00031305.2022.2139294), [GET](https://doi.org/10.18637/jss.v111.i03), [dyadMLM](https://cran.r-project.org/web/packages/dyadMLM/dyadMLM.pdf) | globální obálky pro diagnostiku jiných modelů |

## Co zůstalo neprohledané nebo nepřečtené

**Nepřečtené texty.** Původně nepřečtené práce Kline (2024), Guo a Tang (2021), Hills (1969), Chen et al. (2013), Sánchez et al. (2009), Lin et al. (2002) a Maydeu-Olivares a Liu (2015) byly doplněny 23. 12. 2026 a verdikt nemění. Nepřečtený zůstává elektronický dodatek ke Guo a Tangovi. McNeish byl čten jako preprint. Kyriazos a Poga (2026, s. 10) odkazují na bayesovskou kontrolu jednotlivých reziduálních korelací v pracích Garnier-Villarreal a Jorgensen (2020) a Joo a Lee (2022); ty přečteny nebyly. U vydané verze Fifea et al. byly čteny jen pasáže o hopper plotu; pás ani referenci neobsahují.

**Neprohledané zdroje.** Chybí Google Scholar, ProQuest, příspěvky z konferencí, SEMNET a neanglická literatura, hlavně japonská. Aktuální manuály LISREL a AMOS nebyly k dispozici. Ekonometrické testy diagonální kovariance idiosynkratických složek dostaly jediný dotaz. PsyArXiv a OSF nešlo prohledat přímo.

**Neúplné sledování citací.** Z 944 prací citujících Christensena et al. byla část vyřazena filtrem podle slov v názvu. Citace samotných Guo a Tanga, Hillse a Byukusenge sledovány nebyly.

**Volba časopisu.** Tato zpráva časopisy nesrovnává; požadavky *Behavior Research Methods*, *Practical Assessment, Research, and Evaluation* a dalších byly ověřeny zvlášť v konverzaci dne 23. 12. 2026.

## Závěr

Článek má smysl, pokud se představí jako přenos známé myšlenky do SEM, doplněný o další pořadí a simultánní pás bez nového odhadu modelu. Otevřené uznání Christensena et al., Hillse a Fifea et al. přitom pozici posílí: ukáže, že potřeba je známá a v SEM dosud neuspokojená.

Doporučené pořadí práce: doplnit simulaci s rozptýlenou chybou modelu a se srovnáním proti maximu, Holmově korekci a testu SRMR/CRMR. Guo a Tang výslovně uvádějí, že maximum je méně citlivé na mnoho malých odchylek než testy založené na součtu čtverců (s. 349), takže právě rozptýlená chyba je podmínka, ve které může obálka maximum překonat. *(Zda ho překoná, je domněnka, kterou musí ověřit simulace.)* Teprve její výsledek rozhodne, zda má být hlavním sdělením článku simultánní test, nebo graf s testem maxima.
