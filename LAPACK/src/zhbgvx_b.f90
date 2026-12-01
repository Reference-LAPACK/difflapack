! Saves/restores AB/BB around ZHBGVX (LAPACK destroys band storage in place).
SUBROUTINE ZHBGVX_B(itype, jobz, range, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                    q, ldq, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, iwork, ifail, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, ka, kb, ldab, ldbb, ldq, il, iu, ldz
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX*16, INTENT(INOUT) :: ab(ldab,*), bb(ldbb,*), q(ldq,*)
  COMPLEX*16, INTENT(OUT) :: abd(ldab,*), bbd(ldbb,*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz,*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  COMPLEX*16, INTENT(IN) :: zd(ldz,*)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: ZHBGVX, ZHEMM_EIG_GEN_REVERSE_CORE, LSAME
  COMPLEX*16, ALLOCATABLE :: ad_full(:,:), bd_full(:,:)
  COMPLEX*16, ALLOCATABLE :: ab_save(:,:), bb_save(:,:)
  INTEGER :: kd, i, j, info_core

  info = 0; m = 0
  abd(1:ldab,1:n)=(0.0d0, 0.0d0); bbd(1:ldbb,1:n)=(0.0d0, 0.0d0)
  IF (itype /= 1) THEN; info = -1; RETURN; END IF
  IF (.NOT. LSAME(jobz,'V')) THEN; info = -2; RETURN; END IF
  IF (.NOT. LSAME(range,'A')) THEN; info = -3; RETURN; END IF
  IF (ka /= kb) THEN; info = -6; RETURN; END IF
  kd = ka

  ALLOCATE(ab_save(ldab,n), bb_save(ldbb,n))
  ab_save(1:ldab,1:n) = ab(1:ldab,1:n)
  bb_save(1:ldbb,1:n) = bb(1:ldbb,1:n)
  CALL ZHBGVX(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    ab(1:ldab,1:n) = ab_save(1:ldab,1:n)
    bb(1:ldbb,1:n) = bb_save(1:ldbb,1:n)
    DEALLOCATE(ab_save, bb_save)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -20
    ab(1:ldab,1:n) = ab_save(1:ldab,1:n)
    bb(1:ldbb,1:n) = bb_save(1:ldbb,1:n)
    DEALLOCATE(ab_save, bb_save)
    RETURN
  END IF

  ALLOCATE(ad_full(n,n), bd_full(n,n)); ad_full=(0.0d0, 0.0d0); bd_full=(0.0d0, 0.0d0)
  CALL ZHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad_full, n, bd_full, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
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
END SUBROUTINE ZHBGVX_B
