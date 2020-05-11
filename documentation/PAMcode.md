# Modelling framework and coding conventions  {#PAMcode}

1. @ref codeIntro
2. @ref PLArep
3. @ref setupAndInit
    - @ref dataTables
    - @ref aerosolProperties
    - @ref GCMinit
    - @ref errorsAndWarnings
4. @ref codingConventions
    - @ref dimAndAerosolTypeParams 
    - @ref arraysOnModelGrid 
    - @ref constantArrays
    - @ref otherParams
    - @ref subroutinesAndFunctions

# Introduction {#codeIntro}

This section provides a summary of the modelling framework that is 
available for simulations of aerosol size distributions in the CCCma
Canadian Global Atmospheric Climate Model CanAM4 based on the PLA
method. 

The basic approach is summarized in the next section. In the following
sections, variable names and the basic functionality of the PLA
modelling framework are described. 

The purpose of this documentation is to provide a basis for modifications
and applications of the code. Users are encouraged to add new aerosols
and chemical/microphysical processes by following basic principles 
that are outlined in this document.
An important aspect for the development of the model code was to
provide a flexible framework which puts only minimal constraints on
developers and users in terms of the possible number of aerosol 
species and size resolution. Key chemical, microphysical, and
numerical parameters for aerosols are provided via external input
files. The information in these files is used in the model
to create the necessary variables and their dimensions which reduces
the need for modifications to the model code when changes are
introduced to microphysical properties of the aerosol. However, the user
should be aware that some adjustments to this approach may be
necessary in the future owing to the fact that the approach is still 
under development. 

# PLA Representation of Aerosol Size Distributions {#PLArep}

 The basic numerical approach for the representation of aerosol size
 distributions was described by von Salzen (2006) and Ma et
 al. (2008). According to the PLA method, the aerosol number
 distribution for a given soluble or insoluble aerosol species is
 expressed as a series of orthogonal functions, i.e.,
\n
 \f{equation}{
 \label{eq:pla1}
 n (\varphi) = \sum_{i} n_{i} (\varphi)
 \hspace{12em}(1) 
 \f}
\n
 for the dimensionless size parameter \f$\varphi \equiv \ln (
 R_{p}/R_{0})\f$. \f$R_{0}\f$ is an arbitrary reference radius
 (e.g. 1~\f$\mu\f$) that is required for a dimensionally correct
 formulation. In the basic implementation of the method, \f$R_{p}\f$ is
 the particle radius for dry particles.
\n\n 
 The following set of functions in Eq.(1) is used:
\n
 \f{equation}{
 \label{eq:pla2}
 n_{i}(\varphi) = n_{0,i} \exp\left[{- \psi_{i} \left(\varphi - \varphi_{0,i}\right)^{2}}\right]
 H \left( \varphi - \varphi_{i-1/2} \right) H \left( \varphi_{i+1/2} - \varphi \right)
 \hspace{12em}(2)
 \f}
\n
 where \f$n_{0,i}\f$, \f$\psi_{i}\f$, and \f$\varphi_{0,i}\f$ are basic
 parameters that determine the magnitude, width, respectively mean of
 the distribution. \f$H (x)\f$ denotes the Heaviside step function, i.e.
\n
 \f{equation}{
 H (x) = \begin{cases}
 0 & \text{if {x<0}}  \\
 \frac{1}{2} & \text{if {x=0}}  \\
 1 & \text{if {x>0} } 
 \end{cases}
 \f}
\n 
so that \f$n_{i}=0\f$ outside each section \f$i\f$ with the size range
 \f$\varphi_{i-1/2}\leq\varphi\leq\varphi_{i+1/2}\f$, where
 \f$\varphi_{i+1/2} = \varphi_{i-1/2} + \Delta \varphi_{\star}\f$.
 The properties of the size distribution are allowed to vary between
 different sections in Eq.(2) but are constant within
 each section.
\n 
 Consequently, the aerosol mass size distribution is given by
\n
 \f{equation}{
 \label{eq:pla3}
 m (\varphi) = \frac{4 \pi}{3} \rho_{p} \exp(3
 \varphi) \sum_{i} n_{i} (\varphi)
 \hspace{12em}(3)
 \f}
\n
\n 
 Other moments of the aerosol size distribution can be expressed accordingly.
\n 
 Once the basic PLA parameters \f$n_{0,i}\f$, \f$\psi_{i}\f$, and
 \f$\varphi_{0,i}\f$ are known, the number size distribution is fully
 constrained in the model. The method that was described by von Salzen (2006) is
 used in the model to determine these parameters from the aerosol number and
 mass concentrations, \f$N_{i}\f$, resp. \f$M_{i}\f$. Vice versa, \f$N_{i}\f$,
 resp. \f$M_{i}\f$ can be determined once the basic PLA parameters and the
 density of the (dry) aerosol particles (\f$\rho_{p}\f$) are known.
\n\n 
 In the GCM, the PLA method is used for completely internally (i.e. all
 aerosol particles of a given size have the same chemical composition)
 and externally (i.e. a given particle contains only one individual
 soluble or insoluble component) mixed aerosols. For externally
 mixed aerosols, each distinct aerosol chemical species \f$k\f$ is assumed
 to occupy a fraction \f$f_{m,ik}\f$ of the total (dry) aerosol mass in each
 section \f$i\f$, where
\n
 \f{equation}{
 \label{eq:plafrac}
 f_{m,ik} = \frac{M_{ik}}{M_{i}}
 \hspace{12em}(4)
 \f}
\n
 and where \f$M_{ik}\f$ is the mass of the aerosol species, with
\n
 \f{equation}{
 \label{eq:plamass}
 M_{i} = \sum_{k=1}^{K} M_{ik}
 \hspace{12em}(5)
 \f}
\n
 The total number of aerosol species in each section is denoted by \f$K\f$. Similar
 to internally mixed aerosol, Eqs.(1) and (3)
 represent the number, respectively mass size distributions of the total
 externally mixed aerosol. 2 different sets of PLA base parameters
 (\f$n_{0,i}\f$, \f$\psi_{i}\f$, and \f$\varphi_{0,i}\f$) are used for internally,
 respectively externally mixed aerosol in the model.
\n 


# Model Setup and Initialization {#setupAndInit}

\n 
 In order to be able to use the PLA code, the user will have to provide
 information about the aerosol chemical components that will be used in
 the GCM. The GCM model submission job also needs to contain a
 reference to PLA data tables as described in the following section.
 Furthermore, there are constraints on the number of tracers, their
 names, and their properties which are specified in the GCM submission
 job.
\n\n 
 If the model code will be compiled (\f${\tt samerun=off}\f$ in the GCM
 submission job) The following switches are available in the section
 with the title \f${\tt \#\#\#\mbox{ }update\mbox{ }model\mbox{ }\#\#\#}\f$
 in the GCM submission job:\\
\n
<table> 
 <tr><td>\f${\tt \%df \enspace pla}\f$</td><td>      Enables source code for PLA calculations in the GCM (mandatory)</td></tr>
 <tr><td>\f${\tt \%df \enspace xtrapla}\f$</td><td>  Generates model output for certain PLA results (optional)</td></tr>
</table>
\n 
 It also necessary to specify \f${\tt \%c\mbox{ }sdmod}\f$ in the same
 section of the GCM submission job so that the PLA modules will be
 compiled, if necessary.
\n\n 
 Note that for the current version of the code, single precision is not
 supported. It is therefore necessary to compile the model code in
 double precision (\f${\tt float1=off}\f$ in the critical parameter section
 of the GCM submission job).
\n\n 
 The following programs and scripts currently need to be made available in the user
 directory \f${\tt bin\_aix}\f$ on the frontend (e.g. zeta): \f${\tt proccd,
 sdjcl.cdk, call\_sdtbl.dk, sdtbl.dk}\f$. The user should run the scripts
\n\n
 \f${\tt/users/tor/acrn/rks/public/install\_pla\_links\_frontend}\f$
\n\n
 on the frontend and
\n\n 
 \f${\tt/users/tor/acrn/rks/public/install\_pla\_links\_backend}\f$
\n\n
 on the backend (e.g. alef) which will
 create links to the corresponding files from the user's directories
 \f${\tt bin\_aix}\f$ and \f${\tt bin\_irix}\f$. It is recommended to create these links
 rather than to copy these files so that any future changes and updates to
 these programs and scripts will be propagated to the user. Make sure
 that the correct script is used on the correct computer!
\n\n 
 It is also necessary to install modified versions of \f${\tt gcmparm}\f$
 and \f${\tt gcmparm\_input}\f$ in \f${\tt bin\_aix}\f$ and \f${\tt bin\_irix}\f$ so that the critical
 parameters \f${\tt sdn}\f$ (section @ref dataTables) can be used. Note
 that all GCM submission jobs that are submitted
 after the installation of the modified version of \f${\tt gcmparm}\f$
 need at least to include a statement such as sdn="		0". The scripts
 \n\n
 \f${\tt/users/tor/acrn/rks/public/install\_gcmparm\_link\_frontend}\f$
 \n\n
 and
 \n\n
 \f${\tt/users/tor/acrn/rks/public/install\_gcmparm\_link\_backend}\f$
 \n\n
 will also create links for \f${\tt gcmparm}\f$ and \f${\tt
 gcmparm\_input}\f$. Users should consider to remove these
 links in the directories \f${\tt bin\_aix}\f$ and \f${\tt bin\_irix}\f$ on
 the frontend in case they want to use GCM submission jobs that do not
 contain the parameter \f${\tt sdn}\f$. In that case, the user will no
 longer be able to do any simulations with the PLA code and it will
 be necessary to re-create the links to \f${\tt gcmparm}\f$ and
 \f${\tt gcmparm\_input}\f$ in that case.
\n\n 

## PLA Data Tables {#dataTables}
\n 
 As described in the previous section, the basic PLA parameters
 (\f$n_{0,i}\f$, \f$\psi_{i}\f$, and \f$\varphi_{0,i}\f$) can be determined
 from the aerosol number and mass concentrations (\f$N_{i}\f$ and \f$M_{i}\f$).
 As described by von Salzen (2006), the calculation of these parameters
 depends on the size of the sections, \f$\Delta
 \varphi_{\star}\f$. In particular, coefficients that are used in the
 transformations from number and mass concentrations to the basic PLA
 parameters depend on the size of the sections (von Salzen, 2006). In
 the GCM, tabulated results are used to calculate these coefficients
 at each time step. The necessary PLA data tables for these calculations are
 provided as external model input files.
\n\n 
 In the GCM, different values of \f$\Delta \varphi_{\star}\f$ can in
 principle be used for different externally mixed aerosol species. The
 representation of the size distribution for internally mixed aerosol
 may also be based on a certain grid size. In order to account for
 possible different grid sizes for different types of aerosols in the
 GCM, it is possible to use different PLA data tables for the
 transformations from number and mass concentrations to the basic PLA
 parameters. Each individual PLA data table will be for a unique size
 resolution. The basic PLA tables are saved in text files on the
 computer system in \f${\tt $DATAPATH}\f$ (one table per size resolution
 value \f$\Delta \varphi_{\star}\f$). The values in these tables are
 pre-calculated using the program \f${\tt PRESD}\f$. Values in these tables
 cannot be changed without rerunning the program \f${\tt PRESD}\f$. The
 accuracy of the tabulated values needs to correspond to the accuracy
 of the model calculations (a check will be performed as part of
 the model initialization to ensure that there is no mismatch in accuracies).
\n\n 
 The GCM model submission job contains critical information about the
 PLA data tables that will be used in a simulation.
 The following parameters currently need to be included in the critical
 parameter section of the GCM submission job:
\n
<table> 
<tr><td> \f${\tt sdn}\f$ </td><td> Number of external PLA data tables</td></tr>
<tr><td> \f${\tt sdtabMM}\f$ </td><td> Names of PLA data tables </td></tr>
</table>
\n 
 The format for \f${\tt sdn}\f$ is \f${\tt"\mbox{ }\mbox{ }\mbox{ }\mbox{ }{\it{N}}"}\f$
 (total of 5 characters), where \f${\it{N}}\f$ is a number
 greater than 1 and less than 4 (internal compiler limitations currently
 do not allow any larger number of tables). \f${\it{MM}}\f$ is the number
 for each table with values 01, 02, \dots 0\f${\it{N}}\f$. The syntax for the
 latter parameters is \f${\tt sdtab{\it{MM}}={\it filename}}\f$. Example:
\n\n 
 \f${\tt
 \mbox{ }\mbox{ }sdn="\mbox{ }\mbox{ }\mbox{ }\mbox{ }3" \\
 \mbox{ }\mbox{ }sdtab01=urks\_sdtab\_1.1 \\
 \mbox{ }\mbox{ }sdtab02=urks\_sdtab\_1.2 \\
 \mbox{ }\mbox{ }sdtab03=urks\_sdtab\_1.3
 }\f$
\n\n 
 The approach in the code is to associate an individual size
 distribution (i.e. for an externally aerosol species of for internally
 mixed aerosol) with one of the basic PLA tables that are specified in
 the model submission job. The association algorithm is described later
 in this section.
\n\n 
 Note that the basic PLA code allows abitrary selections of section
 width through appropriate choices of PLA data tables. However, some
 physical parameterization may put constraints on section width. For
 example, coagulation calculations currently require doubling
 of particle volume between section boundaries.
\n\n 


## PLA Aerosol Properties {#aerosolProperties}
\n 
 Another critical input file that needs to be provided via the GCM
 submission job is:
\n
 <table> 
 <tr><td>\f${\tt sdparam}\f$</td><td>  Aerosol-type specific chemical, microphysical, and numerical
 parameters </td></tr>
</table>
\n 
 The syntax is \f${\tt sdparam={\it filename}}\f$. The file with the name
 \f${\it filename}\f$ is generally supplied by the user. It is a text file
 that needs to be made available on the computer system (in \f${\tt
 \$DATAPATH}\f$), e.g. by using the command
 \f${\tt save}\f$.
\n\n 
 The format of the file \f${\tt sdparam}\f$ conforms with the rules
 for Fortran 90/95 \f${\tt namelist}\f$ input records (note, however,
 that the first and last characters that are normally used for
 \f${\tt namelist}\f$ input records, \& and /, are omitted in this file since
 they will be added in the model preprocessing step).
\n\n 
 The file contains the following parameters for chemical,
 microphysical, or numerical properties for each individual chemical
 aerosol component:
\n 
<table>
 <tr><td> \f${\tt DENS}\f$ </td><td> Density (dry) (\f$\rm kg/m^{3}\f$) </td></tr>
 <tr><td> \f${\tt DPST}\f$ </td><td> PLA section size \f$\Delta \varphi_{\star}\f$ </td></tr>
 <tr><td> \f${\tt ISCB}\f$ </td><td> Index of first size section (only for internally mixed aerosol species) </td></tr>
 <tr><td> \f${\tt ISCE}\f$ </td><td> Index of last size section (only for internally mixed aerosol species) </td></tr>
 <tr><td> \f${\tt ISEC}\f$ </td><td> Total number of size sections </td></tr>
 <tr><td> \f${\tt KAPPA}\f$ </td><td> Kappa parameter for bulk microphysical aerosol properties </td></tr>
 <tr><td> \f${\tt MOLW}\f$ </td><td> Molecular weight (\f$\rm kg/mol\f$) </td></tr>
 <tr><td> \f${\tt NAME}\f$ </td><td> Name of the aerosol species </td></tr>
 <tr><td> \f${\tt NUIO}\f$ </td><td> Number of ions from dissociation of the species (=0 for insoluble species) </td></tr>
 <tr><td> \f${\tt PSIM}\f$ </td><td> Reference value of the basic PLA width parameter \f$\psi_{i,m}\f$ [von Salzen, 2006; Eq.~(8)] </td></tr>
 <tr><td> \f${\tt RADB}\f$ </td><td> Radius (dry) of the smallest particle of the distribution (m) </td></tr>
</table>
\n 
 Mandatory parameters for each aerosol component are: \f${\tt NAME, ISEC,
 RADB, PSIM, DENS}\f$. In addition, either \f${\tt NUIO, MOLW}\f$ or \f${\tt
 KAPPA}\f$ need to be specified. Optional parameters are \f${\tt DPST}\f$
 (for externally mixed component) and \f${\tt DPST, ISCE, ISCB}\f$
 (for internally mixed component). The default value for \f${\tt DPST}\f$
 is the grid size from the first PLA data table (\f${\tt
 sdtab01}\f$). Default values for \f${\tt ISCE}\f$ and \f${\tt ISCB}\f$ are
 \f${\tt ISEC}\f$, resp. 1. If \f${\tt DPST}\f$ is specified and if more
 than PLA data table are provided, the code will select that table
 which produces the smallest difference between \f${\tt DPST}\f$ and the
 value of \f$\Delta \varphi_{\star}\f$ on which the tables are based.
\n\n 
 Each aerosol component needs to be flagged either as externally or
 internally mixed aerosol species. Two different flags are used to
 indicate the mixing state:
\n
<table> 
 <tr><td> \f${\tt AEXT}\f$ </td><td>  Externally mixed aerosol species </td></tr>
 <tr><td> \f${\tt AINT}\f$ </td><td>  Internally mixed aerosol species </td></tr>
</table>
\n  
 In the file \f${\tt sdparam}\f$, the mixing state flag precedes the name
 of each chemical, microphysical, or numerical parameter. The mixing
 state flag is followed by the aerosol type identifier \f${\tt
 \%TP({\it{k}})\%}\f$, where \f${\it k}\f$ is a number which is used
 to distinguish between different aerosol components. All
 parameters in the file that belong to a certain aerosol component
 have the same value of \f${\it k}\f$. \f${\it k}\f$ can be any integer number
 between 1 and 1000. Note that the following parameters for internal
 mixtures do not include an aerosol type identifier: \f${\tt ISEC, RADB, DPST, PSIM}\f$.
\n\n 
 The following example shows the input that would be required for
 a combination of different externally and internally mixed aerosol
 species:
\n
\verbatim 
! FIRST EXTERNALLY MIXED AEROSOL TYPE 
AEXT%TP(1)%NAME='SEASALT' 
AEXT%TP(1)%ISEC=2 
AEXT%TP(1)%RADB=0.5E-06 
AEXT%TP(1)%DPST=2. 
AEXT%TP(1)%PSIM=2.5,2.5 
AEXT%TP(1)%DENS=2165. 
AEXT%TP(1)%MOLW=67.18E-03 
AEXT%TP(1)%NUIO=2. 

! SECOND EXTERNALLY MIXED AEROSOL TYPE 
AEXT%TP(2)%NAME='MINDUST' 
AEXT%TP(2)%ISEC=3 
AEXT%TP(2)%RADB=0.2E-06 
AEXT%TP(2)%DPST=1.5 
AEXT%TP(2)%PSIM=1.8,2.,2. 
AEXT%TP(2)%DENS=2650. 
AEXT%TP(2)%MOLW=60.08E-03 
AEXT%TP(2)%NUIO=0. 

! INTERNALLY MIXED AEROSOL 
AINT%ISEC=3 
AINT%RADB=0.04E-06 
AINT%DPST=1.1 
AINT%PSIM=1.2,.7,1. 

! FIRST INTERNALLY MIXED AEROSOL TYPE 
AINT%TP(1)%NAME='(NH4)2SO4' 
AINT%TP(1)%DENS=1769. 
AINT%TP(1)%MOLW=132.13E-03 
AINT%TP(1)%NUIO=3. 

! SECOND INTERNALLY MIXED AEROSOL TYPE 
AINT%TP(2)%NAME='NH4NO3' 
AINT%TP(2)%DENS=1725. 
AINT%TP(2)%MOLW=80.04E-03 
AINT%TP(2)%NUIO=2.
\endverbatim
\n 
 For the above example, two externally mixed (\f${\tt SEASALT}\f$ and \f${\tt
 MINDUST}\f$) and two internally mixed aerosol components (\f${\tt
 (NH4)2SO4}\f$ and \f${\tt NH4NO3}\f$) are specified. Note that all
 internally mixed aerosol components need to fully overlap with
 the size distribution for \f${\tt (NH4)2SO4}\f$ so that
 \f${\tt ISCE}\f$ and \f${\tt ISCB}\f$ should not be specified in that case.
\n\n
 Tracer names usually have special meaning and should not be changed. If
 additional types of aerosol are required in addition to already
 existing types of aerosol, they may be added to the code using
 names that differ from already existing names. For example, the tracer
 name \f${\tt (NH4)2SO4}\f$ is used to indicate in the code that this tracer is
 subject to certain chemical or microphysical processes such as
 gas-to-particle conversion.
\n\n 
 The list of special aerosol components currently is: \f${\tt
 (NH4)2SO4}\f$, \f${\tt NH4NO3}\f$, \f${\tt SEASALT}\f$, \f${\tt ORGCARB}\f$,
 \f${\tt BLCCARB}\f$, \f${\tt MINDUST}\f$. The list of special
 names is provided via the subroutine \f${\tt SDCONF}\f$.
\n\n

 
## GCM Initialization Step {#GCMinit}
\n\n 
 In the GCM initialization step, the information that is contained
 in the file \f${\tt sdparam}\f$ is checked and used to allocate memory
 for arrays in the model. Any critical error that may occur during this
 step (i.e. owing to mismatches or omissions of critical parameters)
 will lead to a model abort which will be accompanied by an error
 message in the GCM output (see following section for explanation of
 error codes). In addition, the GCM will produce a summary of
 aerosol properties and tracer properties which should be reviewed
 by the user to ensure that the correct information is used in the GCM
 simulation. For instance, if used in a simulation, the above example
 may produce the following GCM output:
\n
\verbatim
*** Aerosol Properties

Total number of types of aerosols :   4
                 Externally mixed :   2
                 Internally mixed :   2

Externally mixed types of aerosols

  SEASALT                                                               
  Number of sections        :   2
  Radius range (micron)     :  0.500 -  6.732
  Width of sections         : 2.00000000 -> 1.30000000
    Section    PLA distribution width parameter
      1        2.50 ->   2.50 - 200.00
      2        2.50 ->   2.50 - 200.00
  Density (kg/m3)           : 2165.00
  Molecular weight (g/mol)  :   67.18
  Number of ions            :    2.00

  MINDUST                                                               
  Number of sections        :   3
  Radius range (micron)     :  0.200 -  9.880
  Width of sections         : 1.50000000 -> 1.30000000
    Section    PLA distribution width parameter
      1        1.80 ->   2.00 - 200.00
      2        2.00 ->   2.00 - 200.00
      3        2.00 ->   2.00 - 200.00
  Density (kg/m3)           : 2650.00
  Molecular weight (g/mol)  :   60.08
  Number of ions            :    0.00

Internally mixed types of aerosols

  Number of sections        :   3
  Radius range (micron)     :  0.040 -  1.085
  Width of sections         : 1.10000000 -> 1.10000000
    Section    PLA distribution width parameter
      1        1.20 ->   1.00 - 200.00
      2        0.70 ->   1.00 - 200.00
      3        1.00 ->   1.00 - 200.00

  (NH4)2SO4                                                             
  Density (kg/m3)           : 1769.00
  Molecular weight (g/mol)  :  132.13
  Number of ions            :    3.00

  NH4NO3                                                                
  Density (kg/m3)           : 1725.00
  Molecular weight (g/mol)  :   80.04
  Number of ions            :    2.00

*** Aerosol Tracers

Total number of aerosol tracers :  20 ->  19

Aerosol mass concentration
  Externally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A01              SEASALT               1               16
    A02              SEASALT               2               17
    A03              MINDUST               1               18
    A04              MINDUST               2               19
    A05              MINDUST               3               20
  Internally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A06              (NH4)2SO4             1               21
    A07              NH4NO3                1               22
    A08              (NH4)2SO4             2               23
    A09              NH4NO3                2               24
    A10              (NH4)2SO4             3               25
    A11              NH4NO3                3               26
Aerosol number concentration
  Externally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A12              SEASALT               1               27
    A13              SEASALT               2               28
    A14              MINDUST               1               29
    A15              MINDUST               2               30
    A16              MINDUST               3               31
  Internally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A17              (NH4)2SO4             1               32
    A17              NH4NO3                1               32
    A18              (NH4)2SO4             2               33
    A18              NH4NO3                2               33
    A19              (NH4)2SO4             3               34
    A19              NH4NO3                3               34

Number of wettable aerosol tracers :   8

Aerosol mass concentration
  Externally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A01              SEASALT               1               16
    A02              SEASALT               2               17
  Internally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A06              (NH4)2SO4             1               21
    A07              NH4NO3                1               22
    A08              (NH4)2SO4             2               23
    A09              NH4NO3                2               24
    A10              (NH4)2SO4             3               25
    A11              NH4NO3                3               26
Aerosol number concentration
  Externally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A12              SEASALT               1               27
    A13              SEASALT               2               28
  Internally mixed types of aerosols
  Aerosol Index      Aerosol Type      Section Index     GCM Tracer
    A17              (NH4)2SO4             1               32
    A17              NH4NO3                1               32
    A18              (NH4)2SO4             2               33
    A18              NH4NO3                2               33
    A19              (NH4)2SO4             3               34
    A19              NH4NO3                3               34
\endverbatim
\n
 There are different types of information contained in this
 output. The first section with the title \f${\tt*** Aerosol Properties}\f$
 contains a basic summary of the number of aerosol components. The
 second part of this section provides information about the chemical,
 microphysical, and numerical parameters for each one of the aerosol
 components. The second section with the title \f${\tt*** Aerosol
 Tracers}\f$ provides information about tracer and array indices. The
 latter section therefore indicates how the aerosol mass and number
 concentrations are assigned to actual tracers in the model.
\n 
 For example, in the first section on aerosol properties, the following
 information is provided for sea salt:
\n 
\verbatim
  SEASALT                                                               
  Number of sections        :   2
  Radius range (micron)     :  0.500 -  6.732
  Width of sections         : 2.00000000 -> 1.30000000
    Section    PLA distribution width parameter
      1        2.50 ->   2.50 - 200.00
      2        2.50 ->   2.50 - 200.00
  Density (kg/m3)           : 2165.00
  Molecular weight (g/mol)  :   67.18
  Number of ions            :    2.00
\endverbatim
\n\n 
 The third line indicates that the (dry) particle radius range for the
 size distribution for the \f${\tt SEASALT}\f$ tracer is from 0.500 to
 6.732 \f$\rm \mu m\f$. This is based on the input that was provided in the
 file \f${\tt sdparam}\f$ (i.e. via parameters \f${\tt ISEC, RADB, DPST}\f$)
 for that aerosol component.
\n\n 
 The \f$4^{\rm th}\f$ line indicates that the section size \f$\Delta
 \varphi_{\star} = 2.\f$ that was requested for that component (parameter
 \f${\tt DPST}\f$) was not found in the PLA data tables that are also
 provided in the GCM submission job. Instead, a smaller section size of \f$\Delta
 \varphi_{\star} = 1.3\f$ will be used in the simulation. In order to
 avoid such a substitution of the section size, the user should
 make sure to provide the appropriate PLA data tables that will match
 the information that is contained in the aerosol parameter file \f${\tt
 sdparam}\f$.
\n\n 
 The first number in the \f$6^{\rm th}\f$ and \f$7^{\rm th}\f$ line are the
 specified values of the reference value of the basic PLA width
 parameter for each section (parameter \f${\tt PSIM}\f$), i.e. \f$\psi_{i,m}
 = 2.50\f$. However, the specified values may differ from any of the
 values for the PLA section width parameter \f$\psi_{i}\f$ in the PLA data
 table [von Salzen, 2006; Eq.~(8)]. The PLA data tables contain
 discrete values for the PLA section width parameter. In the above example, the range of the
 tabulated values that will be used is from \f$\psi_{i} =2.50\f$ to
 \f$\psi_{i} =200.00\f$. It may be possible to select a different range
 by providing a PLA data table with a different set of discrete values
 for \f$\psi_{i}\f$ (however, a certain section size-dependent lower limit
 exists, as discussed by von Salzen, 2006).
\n\n 
 In the section with the title \f${\tt*** Aerosol Tracers}\f$, the
 following line indicates that a total of 19 tracers are required in
 the GCM to hold the necessary aerosol number and mass concentrations
 for all of the aerosol components that were specified in the file
 \f${\tt sdparam}\f$:
\n\n 
 \verbatim
 Total number of aerosol tracers : 20 -> 19
 \endverbatim
\n\n 
 Generally, the number of tracers for externally mixed aerosol
 components, \f$N_{t,ext}\f$ can be calculated from the number of sections
 for the aerosol component:
\f{equation}{
 N_{t,ext} = 2 * {\tt ISEC}
 \f}
 owing to the fact that aerosol number and mass concentrations need to
 be provided for each individual section.
\n\n 
 For externally mixed aerosol components, the number of tracers, \f$N_{t,int}\f$, can
 be calculated from
\f{equation}{ 
 N_{t,int} = {\tt ISEC} + \sum_{k=1}^{K_{int}} \left( {\tt ISCE}_{k} -
 {\tt ISCB}_{k} + 1 \right)
 \f}
 where \f$K_{int}\f$ is the number of internally mixed aerosol components
 (= 2 in the above example), \f${\tt ISCE}_{k}\f$ the index of the last
 section for the aerosol component \f$k\f$ (= \f${\tt ISEC}\f$, if not explicitly
 specified in the file \f${\tt sdparam}\f$), and \f${\tt ISCB}_{k}\f$ the index
 of the first section for the aerosol component \f$k\f$ (= 1, if not explicitly
 specified in the file \f${\tt sdparam}\f$).
\n\n 
 However, in the GCM submission job for the above example, a total
 number of 20 tracers was made available for aerosol
 tracers. Generally, in the GCM, all tracers with names
 that have the form \f${\tt A{\it{NN}}}\f$ will be assumed to be aerosol
 tracers. \f${\it{NN}}\f$ is an integer number (\f${\it{NN}}\f$ = \f${\tt 01, 02,
 03, \dots 99}\f$). For example, the GCM submission job for the above
 example contained the following list of tracer names:
\n\n
\verbatim
# tracer names

  it01=LWC;  it02=IWC;  it03=BCO;  it04=BCY;  it05=OCO;  
  it06=OCY;  it07=SSA;  it08=SSC;  it09=DUA;  it10=DUC;  
  it11=DMS;  it12=SO2;  it13=SO4;  it14=HPO;  it15=H2O;  
  it16=A01;  it17=A02;  it18=A03;  it19=A04;  it20=A05;  
  it21=A06;  it22=A07;  it23=A08;  it24=A09;  it25=A10;  
  it26=A11;  it27=A12;  it28=A13;  it29=A14;  it30=A15;  
  it31=A16;  it32=A17;  it33=A18;  it34=A19;  it35=A20;  
  it36=GS6;
\endverbatim
\n\n
According to this list of tracer names, a total of 20 tracers (\f${\tt it16}\f$
 to \f${\tt it35}\f$) are used for the aerosol number and mass
 concentrations. However, the last tracer, \f$\tt it35\f$, is not used
 in the aerosol simulation because only 19 aerosol tracers are
 required for the above example. Tracer \f$\tt it35\f$ is therefore
 redundant. Such redundancy does not cause a model abort but it is
 advise able to avoid redundant aerosol tracers since the overhead
 that is associated with the transport of these tracers may cause
 an unnecessary degradation of model performance.
\n\n 
 Note that all tracers need to be explicitly specified in the GCM
 submission job. It is currently not possible to automatically generate
 a list of GCM tracers that would match the specification of aerosol
 components in the file \f${\tt sdparam}\f$.
\n\n 
 As usual, new tracers can be added to the model by modifying
 the tracer lists in the GCM model submission job and by selecting
 appropriate values for critical parameters such as \f${\tt ntrac}\f$
 (total number of tracers, including non-aerosol tracers) and
 \f${\tt ntraca}\f$ (total number of advected tracers, including
 non-aerosol tracers). It is very important to make sure that the
 parameter indices for tracers in the submission job are consistent
 with the aerosol tracer indices (e.g. for parameters \f${\tt xref01,}\f$
 \dots). Changes to the aerosol specification in the file
 \f${\tt sdparam}\f$ may affect the number and order of tracers in the GCM
 that are associated with the aerosols. The user should therefore make
 sure that the correct tracer parameters are specified in the GCM
 submission job (see information about tracer indices above).
\n\n 
 Finally, for the above example, the lists in the summary tables in the
 last part in the section with the title \f${\tt*** Aerosol Tracers}\f$ provide information
 about the indices and names of the different aerosol tracers in the
 GCM simulation. In this section, the first summary table is for all aerosol tracers in
 the simulation whereas the second summary table (after the line that
 gives the number of wettable aerosol tracers) is for a subset
 of aerosol tracers which are water-soluble (\f${\tt NUIO} > 0\f$).
\n\n 
 For example, the lines
\n\n 
 \verbatim
 Aerosol number concentration
 Externally mixed types of aerosols
 Aerosol Index Aerosol Type Section Index GCM Tracer
 A12 SEASALT 1 27
 \endverbatim
\n\n 
 indicate that the aerosol number concentration for the first section
 for the externally mixed aerosol component \f${\tt SEASALT}\f$ is
 associated with tracer \f${\tt A12}\f$. In the GCM, the internal index for
 that tracer is 27 (which, for example, is the third index for the
 tracer array \f${\tt XROW}\f$ in the physics driver of the model). As
 shown above, the corresponding mass for the first section the
 component \f${\tt SEASALT}\f$ is associated with tracer \f${\tt A01}\f$ and
 GCM tracer index 16.
\n\n 
## Error and Warning Codes {#errorsAndWarnings}
\n
 During the GCM initialization step, a number of errors can
 occur. Critical errors will cause the model abort (via a call to
 the subroutine \f${\tt XIT}\f$). Information about non-critical errors
 will be provided in the GCM output via warning messages (from
 calls to subroutine \f${\tt WRN}\f$. Error and warning message will
 contain the name of the subroutine in which the problem occurred
 and an error index.
\n\n 
 The following is a list of critical problems that may occur in the
 main PLA initialization subroutine \f${\tt SDCONF}\f$, including
 suggestions for solutions:
\n\n
<table>
<tr>
<td style="text-align: left;"><code>XIT</code> Index in <code>SDCONF</code></td>
<td style="text-align: left;">Cause and Potential Solution</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-1</code></td>
<td style="text-align: left;">Mismatch for number of sections for internally mixed aerosol components. Check values for parameters \f${\tt ISCB}\f$ and \f${\tt ISCE}\f$.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-2</code></td>
<td style="text-align: left;">Number of aerosol components from the file \f${\tt sdparam}\f$ is greater than the total number of tracers that are available for aerosol tracers in the GCM. Make sure that the number of aerosol tracers (tracer names \f${\tt A{\it{NN}}}\f$, \f${\it{NN}}\f$ = \f${\tt 01, 02,
03, \dots 99}\f$) is sufficiently large in the GCM submission job.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-3 </code></td>
<td style="text-align: left;">Actual number of PLA data tables does not match the specified number of tables. Check number of tables that are used.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-4 </code></td>
<td style="text-align: left;">Accuracy of calculations in the program that was used to generate the PLA data tables (\f${\tt PRESD}\f$ does not match the accuracy of the PLA calculations in the GCM. Only use PLA data tables that were created for the correct numerical precision (e.g. create tables with the same compiler settings as for the model).</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-5 </code></td>
<td style="text-align: left;">Section width specified in the input file does not allow calculation of coagulation. Make sure that the correct PLA data table is available for simulations including coagulation.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-6 </code></td>
<td style="text-align: left;">Insufficient number of tabulated results in the PLA data table for PLA variable \f$\psi_{i}\f$ for \f$\psi_{i} &gt; 0\) for externally mixed aerosol components. Check PLA data table format.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-7 </code></td>
<td style="text-align: left;">Insufficient number of tabulated results in the PLA data table for PLA variable \f$\psi_{i}\f$ for \f$\psi_{i} &lt; 0\) for externally mixed aerosol components. Check PLA data table format.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-8 </code></td>
<td style="text-align: left;">Insufficient number of tabulated results in the PLA data table for PLA variable \f$\psi_{i}\f$ for \f$\psi_{i} &gt; 0\) for internally mixed aerosol components. Check PLA data table format.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-9 </code></td>
<td style="text-align: left;">Insufficient number of tabulated results in the PLA data table for PLA variable \f$\psi_{i}\f$ for \f$\psi_{i} &lt; 0\) for internally mixed aerosol components. Check PLA data table format.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-10 </code></td>
<td style="text-align: left;">For internally mixed aerosol, the size distribution(s) for one or more of the aerosol components does not fully overlap with the size distribution for aerosol component \f${\tt SEASALT}\f$. Ensure full overlap if using the special aerosol component \f${\tt SEASALT}\f$.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-11 </code></td>
<td style="text-align: left;">For internally mixed aerosol, the size distribution(s) for one or more of the aerosol components does not fully overlap with the size distribution for aerosol component \f${\tt (NH4)2SO4}\f$. Ensure full overlap if using the special aerosol component \f${\tt (NH4)2SO4}\f$.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-12 </code></td>
<td style="text-align: left;">For internally mixed aerosol, the size distribution(s) for one or more of the aerosol components does not fully overlap with the size distribution for aerosol component \f${\tt NH4NO3}\f$. Ensure full overlap if using the special aerosol component \f${\tt NH4NO3}\f$.</td>
</tr>
<tr class="odd">
<td align="right"><code>-13</code></td>
<td align="left">For internally mixed aerosol, the size distribution(s) for one or more of the aerosol components does not fully overlap with the size distribution for aerosol component \f${\tt ORGCARB}\f$. Ensure full overlap if using the special aerosol component \f${\tt ORGCARB}\f$.</td>
</tr>
<tr class="even">
<td align="right"><code>-14</code></td>
<td align="left">For internally mixed aerosol, the size distribution(s) for one or more of the aerosol components does not fully overlap with the size distribution for aerosol component \f${\tt BLCCARB}\f$. Ensure full overlap if using the special aerosol component \f${\tt BLCCARB}\f$.</td>
</tr>
<tr class="odd">
<td align="right"><code>-15</code></td>
<td align="left">For internally mixed aerosol, the size distribution(s) for one or more of the aerosol components does not fully overlap with the size distribution for aerosol component \f${\tt MINDUST}\f$. Ensure full overlap if using the special aerosol component \f${\tt MINDUST}\f$.</td>
</tr>
<tr class="even">
<td align="right"><code>16</code></td>
<td align="left">For externally mixed aerosol, the specified molecular weight for aerosol component \f${\tt SEASALT}\f$ does not match the molecular weight in the code. Correct molecular weight for this component in file \f${\tt sdparam}\f$.</td>
</tr>
<tr class="odd">
<td align="right"><code>-17</code></td>
<td align="left">For internally mixed aerosol, the specified molecular weight for aerosol component \f${\tt (NH4)2SO4}\f$ does not match the molecular weight in the code. Correct molecular weight for this component in file \f${\tt sdparam}\f$.</td>
</tr>
</table>
\n
 The following is a list of non-critical problems that may occur in the
 main PLA initialization subroutine \f${\tt SDCONF}\f$, including
 suggestions for solutions:
\n 
<table>
<tr class="header">
<td style="text-align: left;"><span><code>WRN</code> Index in <span><code>SDCONF</code></td>
<td style="text-align: left;">Cause and Potential Solution</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-1</code></td>
<td style="text-align: left;">The number of aerosol tracers in the GCM exceeds the number of aerosols that is required according to file \f${\tt
sdparam}\f$. Remove redundant aerosol tracers in the GCM submission job to increase efficiency of calculations.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-2</code></td>
<td style="text-align: left;">The reference value of the basic PLA width parameter (\f${\tt PSIM}\f$) is outside the range of the tabulated results in the PLA data table for PLA variable \f$\psi_{i} &gt; 0\f$ for externally mixed aerosol components. Increase (or decrease) \f${\tt PSIM}\f$ or replace the PLA data table to avoid using a wider (or narrower) size distribution than specified in file \f${\tt sdparam}\f$.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-3</code></td>
<td style="text-align: left;">The reference value of the basic PLA width parameter (\f${\tt PSIM}\f$) is outside the range of the tabulated results in the PLA data table for PLA variable \f$\psi_{i} &lt; 0\f$ for externally mixed aerosol components. Decrease (or increase) \f${\tt PSIM}\f$ or replace the PLA data table to avoid using a wider (or narrower) size distribution than specified in file \f${\tt sdparam}\f$.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-4</code></td>
<td style="text-align: left;">The reference value of the basic PLA width parameter (\f${\tt PSIM}\f$) is outside the range of the tabulated results in the PLA data table for PLA variable \f$\psi_{i} &gt; 0\f$ for internally mixed aerosol components. Increase (or decrease) \f${\tt PSIM}\f$ or replace the PLA data table to avoid using a wider (or narrower) size distribution than specified in file \f${\tt sdparam}\f$.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-5</code></td>
<td style="text-align: left;">The reference value of the basic PLA width parameter (\f${\tt PSIM}\f$) is outside the range of the tabulated results in the PLA data table for PLA variable \f$\psi_{i} &lt; 0\f$ for internally mixed aerosol components. Decrease (or increase) \f${\tt PSIM}\f$ or replace the PLA data table to avoid using a wider (or narrower) size distribution than specified in file \f${\tt sdparam}\f$.</td>
</tr>
</table>
\n 
 The following is a list of critical problems that may occur in the
 main PLA initialization subroutine \f${\tt SDREAD}\f$, including
 suggestions for solutions:\\
\n 
<table>
<tr class="header">
<td style="text-align: left;"><span><code>XIT</code> Index in <span><code>SDREAD</code></td>
<td style="text-align: left;">Cause and Potential Solution</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-1</code></td>
<td style="text-align: left;">Error while reading results from file \f${\tt
sdparam}\f$. Check if this file is available.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-2</code></td>
<td style="text-align: left;">Critical parameter check failed for properties and numerical constants for externally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that all mandatory parameters are specified for each aerosol species.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-3</code></td>
<td style="text-align: left;">Critical parameter check failed for the aerosol species name for externally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that aerosol species names are properly specified.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-4</code></td>
<td style="text-align: left;">Critical parameter check failed for properties and numerical constants for internally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that all mandatory parameters are specified for each aerosol species.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-5</code></td>
<td style="text-align: left;">Critical parameter check failed for the aerosol species name for internally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that aerosol species names are properly specified.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-6</code></td>
<td style="text-align: left;">Critical parameter check failed for the basic PLA width parameter (\f${\tt PSIM}\f$) for externally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that the number of specified values for \f${\tt sdparam}\f$ is correct.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-7</code></td>
<td style="text-align: left;">Critical parameter check failed for the basic PLA width parameter (\f${\tt PSIM}\f$) for internally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that the number of specified values for \f${\tt sdparam}\f$ is correct.</td>
</tr>
<tr class="even">
<td style="text-align: right;"><code>-8</code></td>
<td style="text-align: left;">Critical parameter check failed for parameters \f${\tt ISCB}\f$ and/or \f${\tt ISCE}\f$ for internally mixed aerosol species in file \f${\tt sdparam}\f$. Make sure that that at least one aerosol species is available for each section of the size distribution.</td>
</tr>
<tr class="odd">
<td style="text-align: right;"><code>-9</code></td>
<td style="text-align: left;">Critical parameter check failed for aerosol microphysical parameters. Make sure that either \f${\tt NUIO, MOLW}\f$ or \f${\tt KAPPA}\f$ are specified.</td>
</tr>
</table>
\n 
 The PLA data tables are contained in subroutines with the name \f${\tt
 SDTBL\it{NN}}\f$ where , \f${\it{NN}}\f$ = \f${\tt 01, 02,
 03, \dots 99}\f$). If there is an inconsistency between the total number of
 tables that is assumed in the code (i.e. the number of subroutines
 \f${\tt SDTBL\it{NN}}\f$) and the value of the parameter \f$\tt{sdn}\f$
 in the model, submission job, an error message with the code number
 \f$\tt{-1}\f$ will be printed by \f${\tt SDTBL\it{NN}}\f$.
\n\n
#  PLA Coding Conventions {#codingConventions}

idfhafdhj

## Dimension and Aerosol Type Parameters {#dimAndAerosolTypeParams}

hh

## PLA Arrays on Model Grid {#arraysOnModelGrid}

hh

## Constant PLA Arrays {#constantArrays}

hh

## Other parameters {#otherParams}

hh

## PLA Subroutines and Functions {#subroutinesAndFunctions}

hh
