SUBROUTINE DSTEQR_B(compz, n, dd, ed, w, wd, z, zd, ldz, work, workd, info)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: n, ldz
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(OUT) :: dd(n), ed(*)
  DOUBLE PRECISION, INTENT(IN) :: w(n), wd(n), z(ldz,*), zd(ldz,*)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSYMM_EIG_GILES_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: ad(:,:), abar(:,:)
  INTEGER :: i, j, info_core

  info = 0
  IF (n < 1) RETURN
  IF (.NOT. LSAME(compz,'I')) THEN
    info = -1
    RETURN
  END IF
  ALLOCATE(ad(n,n))
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, 'L', w, wd, z, zd, ldz, ad, n, info_core)
  IF (info_core /= 0) THEN; info = info_core; DEALLOCATE(ad); RETURN; END IF
  ALLOCATE(abar(n,n)); abar = 0.0d0
  DO j=1,n
    DO i=j,n
      IF (i==j) THEN
        abar(i,j)=ad(i,j)
      ELSE
        abar(i,j)=0.5d0*ad(i,j)
      END IF
      abar(j,i)=abar(i,j)
    END DO
  END DO
  DO i=1,n; dd(i)=abar(i,i); END DO
  IF (n>1) THEN
    DO i=1,n-1; ed(i)=2.0d0*abar(i+1,i); END DO
  END IF
  DEALLOCATE(ad,abar)
END SUBROUTINE DSTEQR_B

