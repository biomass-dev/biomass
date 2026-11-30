import warnings

from . import ir, syntax


def mass_action_rate(rxn: syntax.Reaction) -> ir.Reaction:
    params = []

    reactants = tuple(rxn.reactants)

    enzymes = tuple(rxn.enzymes) if rxn.enzymes else ()

    repressors = tuple(rxn.repressors) if rxn.repressors else ()

    reactant_refs = [ir.SpeciesRef(name=reactant) for reactant in reactants]
    reactant_refs += [ir.SpeciesRef(name=enzyme) for enzyme in enzymes]
    kf_ref = ir.ParamRef(name=f"kf{rxn.line}", base_name="kf")
    params.append(f"kf{rxn.line}")

    rate_eq = ir.product(kf_ref, *reactant_refs)

    products = tuple(rxn.products)
    reverse_rate_eq = None
    volumes = None
    if rxn.reversible:
        product_refs = [ir.SpeciesRef(name=product) for product in products]
        kr_ref = ir.ParamRef(name=f"kr{rxn.line}", base_name="kr")

        reverse_rate_eq = ir.product(kr_ref, *product_refs)
        params.append(f"kr{rxn.line}")

        volumes = rxn.volumes if rxn.volumes is not None else None

    elif rxn.volumes is not None:
        # unidirectional translocate: the flux is unscaled, but the post-
        # compartment ODE contribution is (Model.differential_equations)
        volumes = rxn.volumes

    return ir.Reaction(
        reactants=reactants,
        products=products,
        enzymes=enzymes,
        repressors=repressors,
        volumes=volumes,
        forward_rate_equation=rate_eq,
        reverse_rate_equation=reverse_rate_eq,
        reversible=rxn.reversible,
        parameters=tuple(params),
        line=rxn.line,
        rule=rxn.rule,
    )


def michaelis_menten_rate(rxn: syntax.Reaction) -> ir.Reaction:
    params = []

    reactants_prod = ir.product(*[ir.SpeciesRef(name=reactant) for reactant in rxn.reactants])

    V_ref = ir.ParamRef(name=f"V{rxn.line}", base_name="V")
    K_ref = ir.ParamRef(name=f"K{rxn.line}", base_name="K")

    if enzymes := rxn.enzymes:
        enzymes = tuple(enzymes)
        enzyme_prod = ir.product(*[ir.SpeciesRef(name=enzyme) for enzyme in enzymes])
        rate_eq = (V_ref * enzyme_prod * reactants_prod) / (K_ref + reactants_prod)
    else:
        enzymes = ()
        rate_eq = (V_ref * reactants_prod) / (K_ref + reactants_prod)

    params.append(f"V{rxn.line}")
    params.append(f"K{rxn.line}")

    if rxn.reversible:
        warnings.warn(
            f"Michaelis-Menten reaction on line {rxn.line} is marked reversible, but the"
            " reverse rate for Michaelis-Menten reactions is not implemented."
            " The reverse rate will not be set.",
            UserWarning,
        )

    return ir.Reaction(
        reactants=tuple(rxn.reactants),
        products=tuple(rxn.products),
        enzymes=enzymes,
        forward_rate_equation=rate_eq,
        reverse_rate_equation=None,
        reversible=False,
        parameters=tuple(params),
        line=rxn.line,
        rule=rxn.rule,
    )


def hill_rate(rxn: syntax.Reaction) -> ir.Reaction:
    params = []

    V_ref = ir.ParamRef(name=f"V{rxn.line}", base_name="V")
    K_ref = ir.ParamRef(name=f"K{rxn.line}", base_name="K")
    n_ref = ir.ParamRef(name=f"n{rxn.line}", base_name="n")

    params.append(f"V{rxn.line}")
    params.append(f"K{rxn.line}")
    params.append(f"n{rxn.line}")

    enzymes = tuple(rxn.enzymes) if rxn.enzymes else ()
    enzyme_prod = ir.product(*[ir.SpeciesRef(name=enzyme) for enzyme in enzymes])
    enzyme_prod_pow = enzyme_prod**n_ref
    if repressors := rxn.repressors:
        repressors = tuple(repressors)

        KF_ref = ir.ParamRef(name=f"KF{rxn.line}", base_name="KF")
        nF_ref = ir.ParamRef(name=f"nF{rxn.line}", base_name="nF")

        params.append(f"KF{rxn.line}")
        params.append(f"nF{rxn.line}")

        repressor_prod = ir.product(
            *[ir.SpeciesRef(name=repressor) for repressor in rxn.repressors]
        )
        rate_eq = (V_ref * enzyme_prod_pow) / (
            K_ref**n_ref + enzyme_prod_pow + (repressor_prod / KF_ref) ** nF_ref
        )
    else:
        repressors = ()
        rate_eq = (V_ref * enzyme_prod_pow) / ((K_ref**n_ref) + enzyme_prod_pow)

    if rxn.reversible:
        warnings.warn(
            f"Hill reaction on line {rxn.line} is marked reversible, but the"
            " reverse rate for Hill reactions is not implemented."
            " The reverse rate will not be set.",
            UserWarning,
        )

    return ir.Reaction(
        reactants=tuple(rxn.reactants),
        products=tuple(rxn.products),
        enzymes=enzymes,
        repressors=repressors,
        forward_rate_equation=rate_eq,
        reverse_rate_equation=None,
        reversible=False,
        parameters=tuple(params),
        line=rxn.line,
        rule=rxn.rule,
    )


def user_defined_rate(rxn: syntax.Reaction) -> ir.Reaction:
    # Parameters are the user-named global variables referenced in the rate
    # expression; their values/flags are defined in the `| ... |` section of
    # this (or another) line.
    rate_eq = ir.expr_from_ast(rxn.ast_expression)
    refs = ir.collect_refs(rate_eq)
    parameters = tuple(refs["parameters"])

    if rxn.reversible:
        warnings.warn(
            f"User-defined reaction on line {rxn.line} is marked reversible, but the"
            " reverse rate for user-defined reactions is not implemented."
            " The reverse rate will not be set.",
            UserWarning,
        )

    return ir.Reaction(
        reactants=tuple(rxn.reactants),
        products=tuple(rxn.products),
        parameters=parameters,
        forward_rate_equation=rate_eq,
        reverse_rate_equation=None,
        reversible=False,
        line=rxn.line,
        rule=rxn.rule,
    )
