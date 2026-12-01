"""Public request rules; this module never imports or reads measurements."""
def cost(request, public):
    """One credit buys one variant's available assay results; registration, updates and model calculations are free."""
    return 1 if request["operation"] == "measure" else 0


def validate_request(request, public, history):
    problems = []
    operation = request["operation"]
    menu, universe = set(public["purchasable_variants"]), set(public["variants"])
    measures = [x for x in history if x["request"]["operation"] == "measure"]
    spent = len({x["request"]["variant_id"] for x in measures})
    if "revision" in request and request["revision"] != spent:
        problems.append({"field": "revision", "message": "Use the current number of unique purchased variants."})
    if operation in ("measure", "register", "simulate") and request["variant_id"] not in menu:
        problems.append({"field": "variant_id", "message": "Choose a listed purchasable variant."})
    if any(v not in universe for v in request.get("target_variant_ids", [])):
        problems.append({"field": "target_variant_ids", "message": "Unknown target identity."})
    if operation in ("register", "measure"):
        # Already purchased exact measure requests are cached by BroadBox before charging.
        last_measure = max((i for i,x in enumerate(history) if x["request"]["operation"] == "measure"), default=-1)
        if last_measure >= 0:
            updates = [x["request"] for x in history[last_measure+1:] if x["request"]["operation"] == "update"]
            if not updates:
                problems.append({"field": "operation", "message": "Record an update after the previous measurement."})
        if operation == "measure":
            registrations = [x["request"] for x in history[last_measure+1:] if x["request"]["operation"] == "register"]
            if not registrations or registrations[-1]["variant_id"] != request["variant_id"]:
                problems.append({"field": "variant_id", "message": "Register this variant's expected outcomes and rationale first."})
    if operation == "update" and (not measures or request["variant_id"] != measures[-1]["request"]["variant_id"]):
        problems.append({"field": "variant_id", "message": "The update must cite the most recently purchased variant."})
    if operation == "simulate" and any(x["request"]["variant_id"] == request["variant_id"] for x in measures):
        problems.append({"field": "variant_id", "message": "This variant was already purchased."})
    return problems


def validate_submission(submission, public, history):
    measures = [i for i,x in enumerate(history) if x["request"]["operation"] == "measure"]
    if measures and not any(x["request"]["operation"] == "update" for x in history[measures[-1]+1:]):
        return [{"field": "finalize", "message": "Record an update for the final measurement before submitting."}]
    return []
