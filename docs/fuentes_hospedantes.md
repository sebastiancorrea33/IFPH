# Fuentes de `datos/referencia/hospedantes.csv`

> Revisión hecha por Claude el 2026-12-01, a pedido de Santiago, para que los textos de enfermedad, hospedantes, síntomas y
> manejo tengan fuente y dejen de ser "ilustrativos". Los artículos se buscaron en PubMed y las guías de extensión en la web.
> Al lado de cada fuente dice si se leyó el **texto completo** o solo el **resumen**.
> Los perfiles de genes (`genes_esperados`) no cambiaron: su fuente está en `docs/perfiles_virulencia.md`.

## 1. Referencias

| Cita corta | Referencia | Qué se leyó |
| --- | --- | --- |
| Potnis et al. 2015 | Potnis N, Timilsina S, Strayer A, et al. *Bacterial spot of tomato and pepper: diverse Xanthomonas species with a wide variety of virulence factors posing a worldwide challenge.* Mol Plant Pathol 16(9):907-920. [doi:10.1111/mpp.12244](https://doi.org/10.1111/mpp.12244) | resumen (PubMed; PMC no entrega el texto) |
| Jibrin et al. 2022 | Jibrin MO, Timilsina S, Minsavage GV, et al. *Bacterial Spot of Tomato and Pepper in Africa: Diversity, Emergence of T5 Race, and Management.* Front Microbiol 13:835647. [doi:10.3389/fmicb.2022.835647](https://doi.org/10.3389/fmicb.2022.835647) | texto completo (PMC9058171) |
| Scherer et al. 2019 | Scherer A, Meadows I, Henson M, Hinchliffe E, Villani S. *Bacterial Spot of Pepper and Tomato.* NC State Extension, Vegetable Pathology Factsheets, 14 feb 2019. <https://content.ces.ncsu.edu/bacterial-spot-of-pepper-and-tomato> | texto completo |
| Abrahamian et al. 2021 | Abrahamian P, Klein-Gordon JM, Jones JB, Vallad GE. *Epidemiology, diversity, and management of bacterial spot of tomato caused by Xanthomonas perforans.* Appl Microbiol Biotechnol 105(16-17):6143-6158. [doi:10.1007/s00253-021-11459-9](https://doi.org/10.1007/s00253-021-11459-9) | resumen |
| Newberry et al. 2023 | Newberry EA, Minsavage GV, Holland A, Jones JB, Potnis N. *Genome-Wide Association to Study the Host-Specificity Determinants of Xanthomonas perforans.* Phytopathology 113(3):400-412. [doi:10.1094/PHYTO-08-22-0294-R](https://doi.org/10.1094/PHYTO-08-22-0294-R) | resumen |
| Subedi et al. 2024 | Subedi A, et al. *Population Genomics Reveals an Emerging Lineage of Xanthomonas perforans on Pepper.* Phytopathology 114(1):241-250. [doi:10.1094/PHYTO-04-23-0128-R](https://doi.org/10.1094/PHYTO-04-23-0128-R) | resumen |
| Adhikari et al. 2019 | Adhikari P, Adhikari TB, Timilsina S, et al. *Phenotypic and Genetic Diversity of Xanthomonas perforans Populations from Tomato in North Carolina.* Phytopathology 109(9):1533-1543. [doi:10.1094/PHYTO-01-19-0019-R](https://doi.org/10.1094/PHYTO-01-19-0019-R) | resumen |
| Kaur et al. 2024 | Kaur A, Minsavage GV, Potnis N, Jones JB, Goss EM. *Evolution of copper resistance in Xanthomonas euvesicatoria pv. perforans population.* mSystems 9(12):e0142724. [doi:10.1128/msystems.01427-24](https://doi.org/10.1128/msystems.01427-24) | resumen |
| Louws et al. 2001 | Louws FJ, Wilson M, Campbell HL, et al. *Field Control of Bacterial Spot and Bacterial Speck of Tomato Using a Plant Activator.* Plant Dis 85(5):481-488. [doi:10.1094/PDIS.2001.85.5.481](https://doi.org/10.1094/PDIS.2001.85.5.481) | resumen |
| Timilsina et al. 2019 | Timilsina S, Kara S, Jacques MA, et al. *Reclassification of Xanthomonas gardneri ... as a later heterotypic synonym of Xanthomonas cynarae ...* Int J Syst Evol Microbiol 69(2):343-349. [doi:10.1099/ijsem.0.003104](https://doi.org/10.1099/ijsem.0.003104) | resumen |
| Preston 2000 | Preston GM. *Pseudomonas syringae pv. tomato: the right pathogen, of the right plant, at the right time.* Mol Plant Pathol 1(5):263-275. [doi:10.1046/j.1364-3703.2000.00036.x](https://doi.org/10.1046/j.1364-3703.2000.00036.x) | resumen (es un perfil de patógeno con secciones de síntomas, epidemiología y control) |
| Timilsina et al. 2017 | Timilsina S, Adkison H, Testen AL, et al. *A Novel Phylogroup of Pseudomonas cichorii Identified Following an Unusual Disease Outbreak on Tomato.* Phytopathology 107(11):1298-1304. [doi:10.1094/PHYTO-05-17-0178-R](https://doi.org/10.1094/PHYTO-05-17-0178-R) | resumen |

## 2. De dónde sale cada dato (con frases textuales de las fuentes)

### Mancha bacteriana (las cuatro *Xanthomonas*)

| Dato en `hospedantes.csv` | Fuente y frase |
| --- | --- |
| Enfermedad: mancha bacteriana, causada por cuatro grupos: *X. euvesicatoria* pv. *euvesicatoria*, pv. *perforans*, *X. hortorum* pv. *gardneri* y *X. vesicatoria* | Jibrin et al. 2022: "Four distinct genetic groups, including Xanthomonas euvesicatoria (proposed name: X. euvesicatoria pv. euvesicatoria), Xanthomonas perforans (proposed name: X. euvesicatoria pv. perforans), Xanthomonas gardneri (proposed name: Xanthomonas hortorum pv. gardneri), and Xanthomonas vesicatoria, are known to cause bacterial spot disease." |
| Hospedantes: tomate, pimentón y ají | Potnis et al. 2015: "primarily tomato (Solanum lycopersicum), pepper (Capsicum annuum) and chilli peppers (Capsicum frutescens)"; "Worldwide distribution of X. euvesicatoria and X. vesicatoria on tomato and pepper" |
| pv. *euvesicatoria*: sobre todo pimentón; pv. *perforans*: sobre todo tomate, y linajes nuevos en pimentón | Newberry et al. 2023: "X. perforans is the dominant pathogen of tomato and X. euvesicatoria that of pepper"; Subedi et al. 2024: "an emerging pathogen of pepper" |
| *X. gardneri*: tomate y pimentón | Timilsina et al. 2019: "Xanthomonas gardneri, a tomato and pepper pathogen" |
| Síntomas generales | Potnis et al. 2015: "Necrotic lesions on all above-ground plant parts"; Jibrin et al. 2022: "coalesced dark-brown necrotic lesions visible on all plant parts"; Scherer et al. 2019: "On tomato, leaf lesions are initially circular and water-soaked and may be surrounded by a faint yellow halo"; "Fruit lesions begin as small, slightly raised blisters, which become dark brown, scab-like" |
| pv. *perforans*: hoja perforada (perdigonada) y síntomas en fruto a veces | Abrahamian et al. 2021: "necrotic lesions that can coalesce and cause a shot-hole appearance. X. perforans can occasionally cause fruit symptoms depending on disease pressure during fruit development" |
| Semilla certificada y plántulas sanas | Scherer et al. 2019: "The most effective management strategy is the use of pathogen-free certified seeds and disease-free transplants"; Potnis et al. 2015: "sanitary measures to minimize pathogen spread through contaminated seed" |
| Tratamiento de semilla | Scherer et al. 2019: "Treat seeds with dilute bleach, hydrochloric acid, or hot water to reduce the potential for seedling infection" y "this seed treatment is not recommended for producers that use pelleted seeds"; Jibrin et al. 2022: "Seed treatment with appropriate chemicals may therefore provide a frontline in disease management" |
| Rotación | Scherer et al. 2019: "Crop rotation to a non-solanaceous crop should be used to avoid pathogen carryover on volunteers and crop residue"; "Avoid fields that have been planted with peppers or tomatoes within one year" |
| Malezas, voluntarias y residuos | Scherer et al. 2019: "Eliminate solanaceous weeds in and around tomato and pepper production areas"; Jibrin et al. 2022: "Solanaceous weeds have been reported to be hosts for the bacterial spot pathogen" |
| Plantas mojadas y riego | Scherer et al. 2019: "Bacteria can move within fields by wind-driven rain, irrigation droplets, aerosols, and the handling of wet plants"; "Do not spray, tie, harvest, or handle wet plants as that can spread the disease" |
| Cobre con mancozeb, preventivo | Scherer et al. 2019: "Use full rates of fixed copper in combination with mancozeb for best results"; "there are no curative products for bacterial spot management" |
| Resistencia al cobre | Potnis et al. 2015: "Chemical control strategies have been a challenge because of resistance by the pathogen"; Kaur et al. 2024: "Copper resistance (CuR) in Xanthomonas euvesicatoria pv. perforans has severely affected the efficacy of copper-based bactericides"; Abrahamian et al. 2021: "BST management mainly relies on copper-based compounds; however, resistance is widespread"; Adhikari et al. 2019: ">95% (n = 290) of the strains were copper tolerant" |
| Acibenzolar-S-metilo | Louws et al. 2001: "Acibenzolar-S-methyl can be integrated as a viable alternative to copper-based bactericides for field management of bacterial spot and speck" |
| Variedades resistentes de pimentón | Jibrin et al. 2022: "Although much progress has been achieved with the management of the pathogen on pepper, managing the disease on tomatoes is still very difficult"; Potnis et al. 2015: "durability of resistance has been elusive" |

### Peca bacteriana (*P. syringae* pv. *tomato*)

Todo sale de las secciones "Disease symptoms", "Epidemiology" y "Disease control" del resumen de Preston 2000:
- **Síntomas:** "Brown-black leaf spots sometimes surrounded by chlorotic margin; dark superficial specks on green fruit; specks on ripe fruit may become sunken, and are surrounded by a zone of delayed ripening. Stunting and yield loss, particularly if young plants are infected."
- **Epidemiología:** "Seed borne. Survives as a saprophyte in plant debris, soil and on leaf surfaces. Dispersed by aerosols and rain splash. Development of disease symptoms favoured by leaf wetness and cool temperatures (55-77 degrees F/13-25 degrees C)."
- **Control:** "Pathogen-free seed and transplants. Resistant and tolerant cultivars. Sanitation, rotation, and drip irrigation to reduce leaf wetness. Some measure of control with bactericides (copper, streptomycin)."
- **Acibenzolar-S-metilo:** Louws et al. 2001: "Disease control was similar or superior to that obtained using a standard copper bactericide program."

La estreptomicina que menciona Preston no se puso en el manejo: es un antibiótico, y Adhikari et al. 2019 encontraron tolerancia a la estreptomicina en el 25 % al 46 % de las cepas de *X. perforans*. Lo decidió Claude; Santiago y el equipo pueden cambiarlo.

### *Pseudomonas cichorii*

- **Hospedante y síntomas:** Timilsina et al. 2017: "tomato foliage and fruit were observed with symptoms similar to bacterial speck"; "These strains were pathogenic on tomato and were also pathogenic on lettuce".
- **Manejo:** **no se encontró una guía de manejo propia de *P. cichorii* en tomate.** Se buscó en PubMed y en guías de extensión. Las guías de UMass y de Agriculture Victoria (Australia) no se pudieron abrir. La de UC IPM que salió en la búsqueda es de otra bacteria (*P. syringae* pv. *apii*, en apio).
  - Por eso el manejo de esta fila está marcado **"por analogía"** con la peca bacteriana (Preston 2000): son bacterias del mismo género, con síntomas parecidos y en el mismo cultivo.
  - Se agregó "confirmar el diagnóstico", porque los síntomas se confunden con la peca.

## 3. Qué cambió frente a la versión ilustrativa

| Fila | Antes | Ahora | Por qué |
| --- | --- | --- | --- |
| Todas | `fuente` empezaba con "ILUSTRATIVO" y el reporte mostraba un aviso | cada recomendación trae su cita; `fuente` lista las referencias | pedido de Santiago |
| *X. hortorum* pv. *gardneri* | "Manchas foliares grandes y oscuras" | síntomas generales de la mancha bacteriana | ninguna fuente revisada describe manchas "grandes" ni síntomas propios de *X. gardneri* |
| *X. vesicatoria* | "Manchas foliares oscuras con halo clorótico" | síntomas generales de la mancha bacteriana | no se encontraron síntomas propios de *X. vesicatoria* |
| Mancha bacteriana (4 filas) | "evitar riego por aspersión", "bactericidas cúpricos" | no mojar ni manipular plantas mojadas; cobre con mancozeb solo preventivo; vigilar resistencia; acibenzolar-S-metilo | así lo dicen las fuentes |
| *P. syringae* pv. *tomato* | síntomas sin fuente | síntomas, condiciones y manejo de Preston 2000 | — |
| *P. cichorii* | "manchas foliares oscuras de borde definido" | síntomas parecidos a la peca (Timilsina et al. 2017); se agregó lechuga como hospedante | la frase anterior no tenía fuente |

## 4. Limitaciones

- Casi todas las fuentes son de Estados Unidos (Florida, Carolina del Norte) y de África. **No se encontró literatura de Colombia** ni se revisó qué productos tienen registro ante el ICA. Antes de recomendar un producto en campo hay que revisarlo.
- De la mayoría de los artículos solo se leyó el resumen (columna "Qué se leyó"). Lo que se puso en `hospedantes.csv` está en esos resúmenes o en los dos textos completos (Jibrin et al. 2022 y Scherer et al. 2019).
- No hay dosis ni frecuencias de aplicación: las fuentes revisadas no las dan para Colombia.
- El manejo de *P. cichorii* es por analogía, como se explica arriba.
- La guía de UF/IFAS *Integrated Management of Bacterial Spot on Tomato in Florida* (EDIS PP353) apareció en la búsqueda, pero el sitio no dejó abrirla. Por eso no se cita.
