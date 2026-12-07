!  DGGEV_D: Forward-mode differentiated DGGEV (generalized non-symmetric)
!
!  Computes generalized eigenvalue derivatives for a pair of real matrices.
!
!  Formula (for distinct eigenvalues):
!    dλ_i = l_i^T (dA - λ_i dB) r_i / (l_i^T B r_i)
!
!  Where l_i, r_i are left/right eigenvectors of the generalized problem.
!  Eigenvalues λ_i = (ALPHAR(i) + i*ALPHAI(i)) / BETA(i).
!
!  On exit: ALPHARD, ALPHAID store the derivative of the eigenvalue
!  (not the individual α components), with BETAD = 0.
!  Eigenvector derivatives (VLD, VRD) are not yet implemented (zeroed).
!
!  IMPORTANT: A and B are overwritten by DGGEV. AD and BD are read-only.
!
!  Reference: Giles (2008), §6; Lancaster (1964).
!
!  =====================================================================
SUBROUTINE DGGEV_D(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                   alphar, alphard, alphai, alphaid, beta, betad, &
                   vl, vld, ldvl, vr, vrd, ldvr, work, lwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *), bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: alphar(*), alphard(*), alphai(*), alphaid(*)
  DOUBLE PRECISION, INTENT(OUT) :: beta(*), betad(*)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  DOUBLE PRECISION, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*)

  DOUBLE PRECISION, PARAMETER :: ZERO = 0.0D0, ONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  INTEGER :: i, j, k, lwmin, info_ev
  DOUBLE PRECISION :: lam_r, lam_i, bi
  DOUBLE PRECISION :: lb_r, lb_i, lb_mag
  DOUBLE PRECISION :: ldab_r, ldab_i, denom
  DOUBLE PRECISION :: t_r, t_i
  DOUBLE PRECISION, ALLOCATABLE :: bsave(:,:), dA_vr(:,:), dB_vr(:,:), B_vr(:,:)

  LOGICAL :: LSAME
  EXTERNAL :: DGGEV, DGEMM, LSAME

  info = 0
  IF (n <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 8 * n
  END IF

  IF (lwork == -1) THEN
    work(1) = DBLE(lwmin)
    RETURN
  END IF
  IF (lwork < lwmin) THEN
    info = -24
    work(1) = DBLE(lwmin)
    RETURN
  END IF

  IF (n == 0) RETURN

  ALLOCATE(bsave(n, n))
  DO j = 1, n
    DO k = 1, n
      bsave(k, j) = b(k, j)
    END DO
  END DO

  CALL DGGEV('V', 'V', n, a, lda, b, ldb, alphar, alphai, beta, &
             vl, ldvl, vr, ldvr, work, lwork, info_ev)
  IF (info_ev /= 0) THEN
    info = info_ev
    DEALLOCATE(bsave)
    RETURN
  END IF

  DO i = 1, n
    alphard(i) = ZERO
    alphaid(i) = ZERO
    betad(i) = ZERO
    DO k = 1, n
      vld(k, i) = ZERO
      vrd(k, i) = ZERO
    END DO
  END DO

  ALLOCATE(dA_vr(n, n), dB_vr(n, n), B_vr(n, n))
  CALL DGEMM('N', 'N', n, n, n, ONE, ad, lda, vr, ldvr, ZERO, dA_vr, n)
  CALL DGEMM('N', 'N', n, n, n, ONE, bd, ldb, vr, ldvr, ZERO, dB_vr, n)
  CALL DGEMM('N', 'N', n, n, n, ONE, bsave, n, vr, ldvr, ZERO, B_vr, n)

  i = 1
  DO WHILE (i <= n)
    IF (ABS(alphai(i)) > EIG_TOL * MAX(ABS(alphar(i)), ABS(beta(i)), ONE)) THEN
      ! Complex conjugate pair at positions i, i+1
      ! v_i = VR(:,i) + i*VR(:,i+1), l_i = VL(:,i) + i*VL(:,i+1)
      ! B*v_i has real part B_vr(:,i), imag part B_vr(:,i+1)
      bi = beta(i)
      IF (ABS(bi) < DEF_TOL) THEN
        info = -100
        DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
        RETURN
      END IF
      lam_r = alphar(i) / bi
      lam_i = alphai(i) / bi

      ! l_i^H B r_i = (VL(:,i) - i*VL(:,i+1))^T (B_vr(:,i) + i*B_vr(:,i+1))
      lb_r = ZERO
      lb_i = ZERO
      DO k = 1, n
        lb_r = lb_r + vl(k,i)*B_vr(k,i) + vl(k,i+1)*B_vr(k,i+1)
        lb_i = lb_i + vl(k,i)*B_vr(k,i+1) - vl(k,i+1)*B_vr(k,i)
      END DO

      lb_mag = lb_r**2 + lb_i**2
      IF (lb_mag < DEF_TOL**2) THEN
        info = -100
        DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
        RETURN
      END IF

      ! (dA - λ dB) r_i:  real part = dA_vr(:,i) - lam_r*dB_vr(:,i) + lam_i*dB_vr(:,i+1)
      !                    imag part = dA_vr(:,i+1) - lam_r*dB_vr(:,i+1) - lam_i*dB_vr(:,i)
      ! l_i^H * that:
      ldab_r = ZERO
      ldab_i = ZERO
      DO k = 1, n
        t_r = dA_vr(k,i) - lam_r*dB_vr(k,i) + lam_i*dB_vr(k,i+1)
        t_i = dA_vr(k,i+1) - lam_r*dB_vr(k,i+1) - lam_i*dB_vr(k,i)
        ldab_r = ldab_r + vl(k,i)*t_r + vl(k,i+1)*t_i
        ldab_i = ldab_i + vl(k,i)*t_i - vl(k,i+1)*t_r
      END DO

      ! Complex division: dλ = ldab / lb
      denom = lb_mag
      alphard(i) = (ldab_r*lb_r + ldab_i*lb_i) / denom
      alphaid(i) = (ldab_i*lb_r - ldab_r*lb_i) / denom
      alphard(i+1) = alphard(i)
      alphaid(i+1) = -alphaid(i)
      betad(i) = ZERO
      betad(i+1) = ZERO

      i = i + 2
    ELSE
      ! Real eigenvalue
      bi = beta(i)
      IF (ABS(bi) < DEF_TOL) THEN
        info = -100
        DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
        RETURN
      END IF
      lam_r = alphar(i) / bi

      ! l_i^T B r_i
      lb_r = ZERO
      DO k = 1, n
        lb_r = lb_r + vl(k,i)*B_vr(k,i)
      END DO
      IF (ABS(lb_r) < DEF_TOL) THEN
        info = -100
        DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)
        RETURN
      END IF

      ! l_i^T (dA - λ dB) r_i
      ldab_r = ZERO
      DO k = 1, n
        ldab_r = ldab_r + vl(k,i) * (dA_vr(k,i) - lam_r*dB_vr(k,i))
      END DO

      alphard(i) = ldab_r / lb_r
      alphaid(i) = ZERO
      betad(i) = ZERO

      i = i + 1
    END IF
  END DO

  DEALLOCATE(bsave, dA_vr, dB_vr, B_vr)

END SUBROUTINE DGGEV_D
