# 20261208 Recalculate Integrated O3N2 from Literature

Here we require published emission line measurements with all 4 quadruplets in O3N2 indicator completed. There are 16 galaxies available by previous works: we take 11 observed normalized values from [Boselli et al. (2013), Table 8](https://doi.org/10.1051/0004-6361/201219200); followed by the dereddened [Gavazzi et al. (2004), Table 7](https://doi.org/10.1051/0004-6361:20034105) for NGC 4189, with Lequeux reddening curve; use the [Moustakas & Kennicutt (2006), Table 4](https://doi.org/10.1086/500971) integrated spectra for NGC 4321 and NGC 4569; and the [Moustakas et al. (2010), Table 3](https://doi.org/10.1088/0067-0049/190/2/233) semi-integrated SINGS radial strips for NGC 4450 and NGC 4579.

So except NGC4189 that already applied interal attenuation correction, we still apply our gas phase E(B-V) with Calzetti curve, and then estimate the O3N2-M13  metallicity. 

Focusing on 10 out of 12 matched pre-peak galaxies, except for NGC4222 and NGC4321 that show 0.5 dex over-estimation than previous works, the rest are similar or even lower. 

|  Galaxy | Class | MAUVE value | Recalculated literature | Difference (dex) |
| ------: | ----: | :---------: | ----------------------: | ---------------: |
| NGC4189 |   Pre |   8.5346    |                  8.5282 |           0.0064 |
| NGC4192 |   Pre |   8.5274    |                  8.5362 |          -0.0088 |
| NGC4222 |   Pre |   8.4534    |                  8.4033 |           0.0502 |
| NGC4254 |   Pre |   8.5441    |                  8.5649 |          -0.0209 |
| NGC4294 |   Pre |   8.3223    |                  8.3351 |          -0.0128 |
| NGC4321 |   Pre |   8.5647    |                  8.5120 |           0.0527 |
| NGC4351 |   Pre |   8.4711    |                  8.4742 |          -0.0031 |
| NGC4383 |   Pre |   8.3716    |                  8.4124 |          -0.0408 |
| NGC4388 | Close |   8.3318    |                  8.3074 |           0.0245 |
| NGC4396 |   Pre |   8.3818    |                  8.3746 |           0.0072 |
| NGC4450 |  Post |   8.4903    |                  8.4307 |           0.0596 |
| NGC4522 | Close |   8.5022    |                  8.4770 |           0.0252 |
| NGC4568 |   Pre |   8.5681    |                  8.6097 |          -0.0416 |
| NGC4569 |  Post |   8.4952    |                  8.4049 |           0.0903 |
| NGC4579 |  Post |   8.5103    |                  8.4985 |           0.0118 |
| NGC4654 | Close |   8.4912    |                  8.5028 |          -0.0116 |

![image-20261208205735979](assets/image-20261208205735979.png)

Then we still replot the MZR. Verital lines highlight the displacement, so the slightly bigger markers with the black edge are the new calculated values.

![image-20261208210121146](assets/image-20261208210121146.png)

Also, we can focus on pre-peak. And I think our integrated values are reliable, and similar to paper1, I still suspect this is due to sampling effect. Again, our scatter to Sanchez2017 FMR plane is 0.060 dex (0.055 dex for 14 galaxies in paper1), which is still smaller than 0.067 dex for CALIFA itself. 

![image-20261208210535081](assets/image-20261208210535081.png)