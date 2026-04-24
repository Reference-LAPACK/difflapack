! Saves/restores AB/BB around DSBGVD (LAPACK destroys band storage in place).
SUBROUTINE DSBGVD_B(itype, jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                    w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ka, kb, ldab, ldbb, ldz, lwork, liwork
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab,*), bb(ldbb,*), work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  DOUBLE PRECISION, INTENT(OUT) :: abd(ldab,*), bbd(ldbb,*), w(*), z(ldz,*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz,*)
  LOGICAL :: LSAME
  EXTERNAL :: DSBGVD, DSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: ad_full(:,:), bd_full(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: ab_save(:,:), bb_save(:,:)
  INTEGER :: kd, i, j, info_core

  info=0; abd(1:ldab,1:n)=0.0d0; bbd(1:ldbb,1:n)=0.0d0
  IF (itype /= 1) THEN; info=-1; RETURN; END IF
  IF (.NOT. LSAME(jobz,'V')) THEN; info=-2; RETURN; END IF
  IF (ka /= kb) THEN; info=-5; RETURN; END IF
  kd = ka
  ALLOCATE(ab_save(ldab,n), bb_save(ldbb,n))
  ab_save(1:ldab,1:n) = ab(1:ldab,1:n)
  bb_save(1:ldbb,1:n) = bb(1:ldbb,1:n)
  CALL DSBGVD(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    ab(1:ldab,1:n) = ab_save(1:ldab,1:n)
    bb(1:ldbb,1:n) = bb_save(1:ldbb,1:n)
    DEALLOCATE(ab_save, bb_save)
    RETURN
  END IF
  ALLOCATE(ad_full(n,n), bd_full(n,n)); ad_full=0.0d0; bd_full=0.0d0
  CALL DSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad_full, n, bd_full, n, info_core)
  IF (info_core /= 0) THEN
    info=info_core
    ab(1:ldab,1:n) = ab_save(1:ldab,1:n)
    bb(1:ldbb,1:n) = bb_save(1:ldbb,1:n)
    DEALLOCATE(ad_full,bd_full)
    DEALLOCATE(ab_save, bb_save)
    RETURN
  END IF
  IF (LSAME(uplo,'L')) THEN
    DO j=1,n; DO i=j,MIN(n,j+kd)
      abd(1+i-j,j)=ad_full(i,j); bbd(1+i-j,j)=bd_full(i,j)
    END DO; END DO
  ELSE
    DO j=1,n; DO i=MAX(1,j-kd),j
      abd(kd+1+i-j,j)=ad_full(i,j); bbd(kd+1+i-j,j)=bd_full(i,j)
    END DO; END DO
  END IF
  DEALLOCATE(ad_full,bd_full)
  ab(1:ldab,1:n) = ab_save(1:ldab,1:n)
  bb(1:ldbb,1:n) = bb_save(1:ldbb,1:n)
  DEALLOCATE(ab_save, bb_save)
END SUBROUTINE DSBGVD_B

