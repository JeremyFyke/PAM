!> \file
!> \brief Basic constants and arrays for dust emission.
!!
!! @authors K. von Salzen, M. Lazare, Y. Peng, R. Digby
!
!-----------------------------------------------------------------------

module duparm
  !
 implicit none
  !
  !       * array dimensions
  !
  integer, parameter :: nbins  = 192  !< Number of particle classes
  integer, parameter :: nsoils =  17  !< Number of soil types
  integer, parameter :: nmodes =   4  !< Number of soil population modes
  !
  !       * adjustable parameter: scale factor for wind stress threshold
  !         NOTE that this parameter is overwritten by the namelist-specified value
  !         when PAM is run within the CanAM model framework
  !
  real :: cuscpla = 1.25 !< scale factor for wind stress threshold
  !
  real, dimension(nbins) :: uth !< threshold wind friction vel for a smooth dry surface [cm/s]
  real, dimension(nsoils,nbins) :: mrel !< mass distribution of each soil type [dimensionless]
  real, dimension(nsoils,nbins) :: mcum !< cumulative mass distribution of each soil type [dimensionless]
  real, dimension(nsoils,nbins) :: srel !< "relative surface" distribution of each soil type [dimensionless]
  !
  !       * soil particle size parameters (cm) s
  !
  real, parameter :: dmin = 0.00001 !< Minimum particle diameter [cm]
  real, parameter :: dstep = 0.0365 !< Diameter increment [cm]
  !
  !       * reynolds constants and threshold value
  !
  real, parameter :: a_rnolds = 1331.647   !< Reynolds A constant
  real, parameter :: b_rnolds = 0.38194    !< Reynolds B constant
  real, parameter :: x_rnolds = 1.561228   !< Reynolds X constant
  real, parameter :: d_thrsld = 0.00000231 !< Reynolds threshold
  !
  !       * air and soil characteristics
  !
  real, parameter :: rhoa = 0.001227 !< Air density [g/cm^3]
  real, parameter :: rhop = 2.65     !< Soil particle density [g/cm^3]
  real, parameter :: z0s = 0.001     !< Surface roughness of smooth erodible surface [cm]
  real, parameter :: x12 = 0.        !< Separation between roughness element types - ideally would not use 
  !                                  !< zero but that's what Yiran used and I am leaving it for now.
  !
  !       * misc other parameters 
  !
  real, parameter :: pi = 4. * atan(1.0) !< Pi

  !
  ! To run PAM without CanAM, we would need to provide a bare fraction
  !
  logical :: cccmabf = .true.        !< default true: use barefrac from land model
  real :: w0 = 0.25       !< soil moisture threshold for dust emissions
  !
  ! indices for dividing 192-bin distribution into fine and coarse modes (for both bulk and PAM)
  ! note that this excludes the coarsest dust, which corresponds to ~ d>10um
  !
  integer, parameter :: imin_fine   =   1 !< index of first size bin that will go into fine mode
  integer, parameter :: imax_fine   =  72 !< index of  last size bin that will go into fine mode
  integer, parameter :: imin_coarse =  73 !< index of first size bin that will go into coarse mode
  integer, parameter :: imax_coarse = 144 !< index of  last size bin that will go into coarse mode
  !
  !   soil type data
  !
  !       solspe --> soil characteristics:
  !
  !       4 soil populations: coarse sand, medium/fine sand, silt, clay
  !       17 soil types: mixtures of the 4 populations in different ratios
  !
  !       Textures from Zobler 1986, with data taken from Tegen 2002: 
  !           soil type 1 : coarse
  !           soil type 2 : medium
  !           soil type 3 : fine
  !           soil type 4 : coarse medium
  !           soil type 5 : coarse fine (not currently used)
  !           soil type 6 : medium fine
  !           soil type 7 : coarse, medium, fine
  !           soil type 8 : organic (not currently used)
  !           soil type 9 : ice (not currently used)
  !
  !      Paleo lake data from Tegen 2002:
  !           soil type 10 : potential lakes (silt)
  !           soil type 11 : potential lakes (clay)
  !           soil type 12 : potential lakes australia (not currently used)
  !      
  !      Optional Asian soils, with data taken from Cheng 2008:
  !           soil type 13 : Asian taklimakan
  !           soil type 14 : Asian loess
  !           soil type 15 : Asian gobi
  !           soil type 16 : Asian desert and sandland*
  !           soil type 17 : Asian other mixture soil*
  !    
  !      Note that the values in solspe for types 16 and 17 are 
  !      backwards from the values in Cheng 2008 (ie solspe 
  !      row 16 contains the data for soil type 17 and vice versa).
  !
  !      solspe contents: 
  !          17 rows (1 per soil type)
  !          14 values per row: 
  !             - (dmed, sigma, fraction) for each of the 4 populations 
  !               making up the soil type, where: 
  !                 - dmed = mean particle diameter for lognormal mode
  !                 - sigma = standard deviation of lognormal mode
  !                 - fraction = fraction of this soil type made up 
  !                   of this population type
  !             - ratio of vertical to horizontal dust fluxes
  !             - residual moisture (does not appear to be used - see below)
  !
  !      One might expect that the (dmed, sigma) values of each population 
  !      are the same for all 17 soil types, and only the fraction would vary. 
  !      This is true for soil types 1-12 but not types 13-17 (see below).
  !
  !      Notes on data sources and values: 
  !
  !          Soil types 1-9:
  !            - see https://ntrs.nasa.gov/api/citations/19880007713/downloads/19880007713.pdf
  !              for description of Zobler data (original publication is hard to find)
  !            - (dmed,sigma) for the 4 populations are taken from 
  !              Tegen 2002 Table 1 but with more sig figs on dmed?
  !                -  coarse sand:  Tegen 710 um, here 0.0707 cm
  !                -  fine sand:    Tegen 160 um, here 0.0158 cm
  !                -  coarse sand:  Tegen  15 um, here 0.0015 cm
  !                -  coarse sand:  Tegen   2 um, here 0.0002 cm
  !            - fractional compositions are taken from Tegen 2002 Table 2
  !            - not sure where ratio of vert to horiz flux or resid moisture 
  !              are taken from (Tegen uses 1 ratio per popn but here we have 
  !              different values for each soil type)
  !            - soil types 8/9 (organic, ice): even split b/w the 4 popn types, 
  !              but flux ratio = 0 so will not get emissions from these types.
  !
  !          Soil types 10-12:
  !            - types 10/12 are Tegen 2002 "Lacustrine" (100% silt)
  !              and differ in dmed (15um like other silt, or 27um for 
  !              australia) based on 1 site measurement (see Tegen 2002)
  !            - type 11 is 100% clay with dmed,sig as per types 1-9
  !              motivated by "We therefore assume that silt-sized aggregates 
  !              from preferential sources are separated into clay-sized particles 
  !              when the surface wind speed exceeds 10m/s." - Tegen 2002
  !            - all 3 use flux ratio 1e-5 as per Tegen Lacustrine 
  !              and residual moisture of 0.25 (?)
  !
  !          Soil types 13-17:
  !            - values taken from Cheng 2008 table 1
  !            - 4 populations are slightly different: fine mode, coarse mode, 
  !              silt, clay instead of fine sand, coarse sand, silt, clay
  !            - (dmed,sigma) for fine/coarse mode from Cheng 2008 are used 
  !              as fine/coarse sand in solspe here. They differ across the 5 soil 
  !              types. (dmed,sigma) for silt and clay are the same as types 1-12.
  !            - As mentioned above: solspe row 16 contains data for soil type 17 
  !              and vice versa (labels for types 13-17 match the sequence of types
  !              in Cheng table 1, but values for the last 2 rows are swapped). 
  !              Presumably this is a mistake.
  !
  !         Residual soil moisture
  !           - We apply a soil moisture correction to threshold wind friction velocity
  !             using a relation from Fecan 1999 (eqn 15; see also Cheng 2008 eqns 3-5). 
  !           - This correction depends on a value w' which Fecan 1999 describes as a 
  !             threshold moisture level which is calculated as a function of the clay 
  !             content of the soil: w' = 0.0014(%clay)^2 + 0.17(%clay)
  !           - In Cheng 2008 this quantity is referred to, without explanation, as the 
  !             "residual soil moisture"; the same is done in the original documentation 
  !             of solspe, so I assume that the final column is supposed to be w'. 
  !           - However: 
  !               - The values in solspe don't match the results of the equation above
  !                 (unless I've made a mistake)
  !               - The code doesn't actually use the "residual moisture" from solspe  
  !                 anywhere that I can find. 
  !               - Instead, the code calculates w' on the fly based on the clay  
  !                 fraction of each soil type.
  !
  real,  dimension(14,nsoils), parameter :: solspe = reshape( &!<
  !
          [0.0707, 2.0, 0.43, 0.0158, 2.0, 0.40, 0.0015, &
           2.0, 0.17, 0.0002, 2.0, 0.00, 2.1e-06, 0.20, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.37, 0.0015, &
           2.0, 0.33, 0.0002, 2.0, 0.30, 4.0e-06, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0015, &
           2.0, 0.33, 0.0002, 2.0, 0.67, 1.0e-07, 0.50, &
           0.0707, 2.0, 0.10, 0.0158, 2.0, 0.50, 0.0015, &
           2.0, 0.20, 0.0002, 2.0, 0.20, 2.7e-06, 0.23, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.50, 0.0015, &
           2.0, 0.12, 0.0002, 2.0, 0.38, 2.8e-06, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.27, 0.0015, &
           2.0, 0.25, 0.0002, 2.0, 0.48, 1.0e-07, 0.36, &
           0.0707, 2.0, 0.23, 0.0158, 2.0, 0.23, 0.0015, &
           2.0, 0.19, 0.0002, 2.0, 0.35, 2.5e-06, 0.25, &
           0.0707, 2.0, 0.25, 0.0158, 2.0, 0.25, 0.0015, &
           2.0, 0.25, 0.0002, 2.0, 0.25, 0.0e-00, 0.50, &
           0.0707, 2.0, 0.25, 0.0158, 2.0, 0.25, 0.0015, &
           2.0, 0.25, 0.0002, 2.0, 0.25, 0.0e-00, 0.50, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0015, &
           2.0, 1.00, 0.0002, 2.0, 0.00, 1.0e-05, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0015, &
           2.0, 0.00, 0.0002, 2.0, 1.00, 1.0e-05, 0.25, &
           0.0707, 2.0, 0.00, 0.0158, 2.0, 0.00, 0.0027, &
           2.0, 1.00, 0.0002, 2.0, 0.00, 1.0e-05, 0.25, &
           0.0442, 1.5, 0.03, 0.0084, 1.5, 0.85, 0.0015, &
           2.0, 0.11, 0.0002, 2.0, 0.02, 1.9e-06, 0.12, &
           0.0450, 1.5, 0.00, 0.0070, 1.5, 0.33, 0.0015, &
           2.0, 0.50, 0.0002, 2.0, 0.17, 1.9e-04, 0.15, &
           0.0457, 1.8, 0.31, 0.0086, 1.5, 0.22, 0.0015, &
           2.0, 0.34, 0.0002, 2.0, 0.12, 3.9e-05, 0.13, &
           0.0293, 1.8, 0.39, 0.0090, 1.5, 0.16, 0.0015, &
           2.0, 0.35, 0.0002, 2.0, 0.10, 3.1e-05, 0.13, &
           0.0305, 1.5, 0.46, 0.0101, 1.5, 0.41, 0.0015, &
           2.0, 0.10, 0.0002, 2.0, 0.03, 2.8e-06, 0.12], [14, nsoils])
  !
end module duparm
