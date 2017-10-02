#!/bin/sh
set -ex

package=~/PLA/SVN/pam/
output=~/PLA/SVN/pam/canam5/PAMdev/

# priority modules

sdir='gen'
cp ${output}${sdir}/mod_fpdef.f90 ${package}all.f90
cat ${package}all.f90 ${output}${sdir}/mod_mbnds.f90 > tmp.f ; mv tmp.f ${package}all.f90
cat ${package}all.f90 ${output}${sdir}/mod_sdtmp.f90 > tmp.f ; mv tmp.f ${package}all.f90
cat ${package}all.f90 ${output}${sdir}/mod_sdparm.f90 > tmp.f ; mv tmp.f ${package}all.f90
cd ${output}${sdir}
ls -1 > ${package}tmpf
FILES=`grep mod_ ${package}tmpf`
cd $package
for fil in $FILES ; do
  if [ $fil != "mod_mbnds.f90" ] && [ $fil != "mod_fpdef.f90" ] && [ $fil != "mod_sdparm.f90" ] && [ $fil != "mod_sdtmp.f90" ] ; then 
    NAME=`echo "$fil" | cut -d'.' -f1`
    if [ -e ${package}all.f90 ] ; then
      cat ${package}all.f90 ${output}${sdir}/${fil} > tmp.f ; mv tmp.f all.f90
    else
      cp ${output}${sdir}/$fil ${package}all.f90
    fi
  fi
done
rm -f ${package}tmpf

# all modules

ls -1 $output > ${package}tmpf
SUBDIR=`grep -v gen ${package}tmpf`
rm -f ${package}tmpf
for sdir in $SUBDIR ; do
  if [ $sdir != "scripts" ] ; then
    cd ${output}${sdir}
    ls -1 > ${package}tmpf
    if [ `grep -c mod_ ${package}tmpf` -ne 0 ] ; then
      FILES=`grep mod_ ${package}tmpf`
      cd $package
      for fil in $FILES ; do
        NAME=`echo "$fil" | cut -d'.' -f1`
        if [ -e ${package}all.f90 ] ; then
          cat ${package}all.f90 ${output}${sdir}/${fil} > tmp.f ; mv tmp.f all.f90
        else
          cp ${output}${sdir}/$fil ${package}all.f90
        fi
      done
    fi
    rm -f ${package}tmpf
  fi
done

# subroutines

SUBDIR=`ls -1 $output`
for sdir in $SUBDIR ; do
  if [ $sdir != "scripts" ] ; then
    cd ${output}${sdir}
    ls -1 > ${package}tmpf
    if [ `grep -c -v mod_ ${package}tmpf` -ne 0 ] ; then
      FILES=`grep -v mod_ ${package}tmpf`
      cd $package
      for fil in $FILES ; do
        NAME=`echo "$fil" | cut -d'.' -f1`
        if [ -e ${package}all.f90 ] ; then
          cat ${package}all.f90 ${output}${sdir}/${fil} > tmp.f ; mv tmp.f all.f90
        else
          cp ${output}${sdir}/$fil ${package}all.f90
        fi
      done
    fi
    rm -f ${package}tmpf
  fi
done

mv ${package}all.f90 ${package}pamlib.f90
