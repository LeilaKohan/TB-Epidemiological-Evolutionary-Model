using StructuralIdentifiability

tb_poly = @ODEmodel(
    # ---- ODEs (N is inlined everywhere) ----
    S'(t) = Lambda
            - beta1*S(t)*I(t)/(S(t)+L(t)+I(t)+T(t)+R(t))
            - (beta0*z1(t))*S(t)*T(t)/(S(t)+L(t)+I(t)+T(t)+R(t))
            - mu*S(t)
            + rho*R(t),

    L'(t) = beta1*S(t)*I(t)/(S(t)+L(t)+I(t)+T(t)+R(t))
            + (beta0*z1(t))*S(t)*T(t)/(S(t)+L(t)+I(t)+T(t)+R(t))
            - (mu + eta + k1)*L(t),

    I'(t) = eta*L(t)
            - (mu + gamma1 + k2 + nu1)*I(t),

    T'(t) = k1*L(t) + k2*I(t)
            - (mu + gamma0*z2(t) + nu2)*T(t),

    R'(t) = gamma1*I(t)
            + gamma0*z2(t)*T(t)
            - (mu + rho)*R(t),

    # ---- Trait equation u'(t) ----
    u'(t) = sigma^2 * (
              ( (eta/(mu+eta+k1))
                * (k2/(mu+gamma1+k2+nu1)) )
                * (-(beta0/(phi^2))*u(t)*z1(t))
                * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

            + ( (k1/(mu+eta+k1)) )
                * (-(beta0/(phi^2))*u(t)*z1(t))
                * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

            + ( (eta/(mu+eta+k1))
                * (beta1/(mu+gamma1+k2+nu1)) )
                * (-(gamma0/(psi^2))*u(t)*z2(t))
                * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

            - (-(gamma0/(psi^2))*u(t)*z2(t))
           ),

    # ---- Auxiliary variables ----
    # z1 = exp(-u^2/(2phi^2))
    # z2 = exp(-u^2/(2psi^2))

    z1'(t) = z1(t) * (-(u(t)/(phi^2))) * (
               sigma^2 * (
                   ( (eta/(mu+eta+k1))
                     * (k2/(mu+gamma1+k2+nu1)) )
                     * (-(beta0/(phi^2))*u(t)*z1(t))
                     * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

                 + ( (k1/(mu+eta+k1)) )
                     * (-(beta0/(phi^2))*u(t)*z1(t))
                     * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

                 + ( (eta/(mu+eta+k1))
                     * (beta1/(mu+gamma1+k2+nu1)) )
                     * (-(gamma0/(psi^2))*u(t)*z2(t))
                     * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

                 - (-(gamma0/(psi^2))*u(t)*z2(t))
               )
            ),

    z2'(t) = z2(t) * (-(u(t)/(psi^2))) * (
               sigma^2 * (
                   ( (eta/(mu+eta+k1))
                     * (k2/(mu+gamma1+k2+nu1)) )
                     * (-(beta0/(phi^2))*u(t)*z1(t))
                     * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

                 + ( (k1/(mu+eta+k1)) )
                     * (-(beta0/(phi^2))*u(t)*z1(t))
                     * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

                 + ( (eta/(mu+eta+k1))
                     * (beta1/(mu+gamma1+k2+nu1)) )
                     * (-(gamma0/(psi^2))*u(t)*z2(t))
                     * (S(t)/(S(t)+L(t)+I(t)+T(t)+R(t)))

                 - (-(gamma0/(psi^2))*u(t)*z2(t))
               )
            ),

    # ---- Outputs (measured) ----
    y1(t) = k1*L(t) + k2*I(t),
    y2(t) = nu1*I(t) + nu2*T(t),
    y3(t) = u(t)
)

# ---- Local structural identifiability ----
loc = assess_local_identifiability(tb_poly)

# ---- Parameter-specific structural identifiability ----
pars = [Lambda, beta0, beta1, eta, gamma0, gamma1,
        k1, k2, mu, nu1, nu2, phi, psi, rho, sigma]

loc_pars = assess_local_identifiability(
    tb_poly,
    funcs_to_check=pars
)


