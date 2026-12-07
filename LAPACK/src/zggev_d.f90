!  ZGGEV_D: Forward-mode differentiated ZGGEV (generalized complex non-symmetric)
!
!  Formula: dλ_i = l_i^H (dA - λ_i dB) r_i / (l_i^H B r_i)
!
!  ZGGEV returns complex ALPHA and BETA, so λ = ALPHA/BETA.
!  On exit: ALPHAD stores dλ, BETAD = 0.
!
!  =====================================================================
SUBROUTINE ZGGEV_D(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                   alpha, alphad, beta, betad, &
                   vl, vld, ldvl, vr, vrd, ldvr, &
                   work, lwork, rwork, rworkd, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  COMPLEX*16, INTENT(OUT) :: alpha(*), alphad(*), beta(*), betad(*)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  COMPLEX*16, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  COMPLEX*16, INTENT(INOUT) :: work(*)
  DOUBLE PRECISION, INTENT(INOUT) :: rwork(*), rworkd(*)

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0), CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  INTEGER :: i, j, k, lwmin, info_ev
  COMPLEX*16 :: lam, lb, ldab, t
  COMPLEX*16, ALLOCATABLE :: bsave(:,:), dA_vr(:,:), dB_vr(:,:), B_vr(:,:)

  LOGICAL :: LSAME
  EXTERNAL :: ZGGEV, ZGEMM, LSAME

  info = 0
  IF (n <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * n
  END IF

  IF (lwork == -1) THEN
    work(1) = DCMPLX(DBLE(lwmin), 0.0D0)
    RETURN
  END IF

  IF (n == 0) RETURN

  ALLOCATE(bsave(n, n))
  DO j = 1, n
    DO k = 1, n
      bsave(k, j) = b(k, j)
    END DO
  END DO

  CALL ZGGEV('V', 'V', n, a, lda, b, ldb, alpha, beta, &
             vl, ldvl, vr, ldvr, work, lwork, rwork, info_ev)
  IF (info_ev /= 0) THEN
    info = info_ev
    DEALLOCATE(bsave)
    RETURN
  END IF

  DO i = 1, n
    alphad(i) = CZERO
    betad(i) = CZERO
    DO k = 1, n
      vld(k, i) = CZERO
      vrd(k, i) = CZERO
    END DO
  END DO

  ALLOCATE(dA_vr(n, n), dB_vr(n, n), B_vr(n, n))
  CALL ZGEMM('N', 'N', n, n, n, CONE, ad, lda, vr, ldvr, CZERO, dA_vr, n)
  CALL ZGEMM('N', 'N', n, n, n, CONE, bd, ldb, vr, ldvr, CZERO, dB_vr, n)
  CALL ZGEMM('N', 'N', n, n, n, CONE, bsave, n, vr, ldvr, CZERO, B_vr, n)

  DO i = 1, n
    IF (ABS(beta(i)) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
      RETURN
    END IF
    lam = alpha(i) / beta(i)

    ! l_i^H B r_i
    lb = CZERO
    DO k = 1, n
      lb = lb + CONJG(vl(k,i)) * B_vr(k,i)
    END DO
    IF (ABS(lb) < DEF_TOL) THEN
      info = -100
      DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
      RETURN
    END IF

    ! l_i^H (dA - λ dB) r_i
    ldab = CZERO
    DO k = 1, n
      t = dA_vr(k,i) - lam * dB_vr(k,i)
      ldab = ldab + CONJG(vl(k,i)) * t
    END DO

    alphad(i) = ldab / lb
    betad(i) = CZERO
  END DO

  DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)

END SUBROUTINE ZGGEV_D
