using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Solving;

/// <summary>
/// 1 + 1 = 2 derived from first principles three times over. The first proof works in second-order Peano arithmetic, with the rules of
/// equality stated and addition justified by Dedekind's recursion theorem, and then rules out 2 being 0 or 1. The second counts a disjoint
/// union of von Neumann sets, with ordered pairs, counting and its well-definedness all made explicit, and shows that counting satisfies the
/// same recursion equations, so both proofs are about one addition. The third follows Principia Mathematica, where numbers are classes of
/// equinumerous classes in a single type. Every formula shown is a theorem of the system it is stated in, and every equation and inequation
/// is checked numerically under the reading S(x) = x + 1.
/// </summary>
public static class OverkillArithmetic
{
    private static readonly (string Caption, string? Source)[] Proof =
    [
        ("Part I. The rules of equality. Every step that follows rewrites one equation into another, and these four rules decide which rewrites are allowed.", null),
        ("Rule E1, reflexivity. Every term is equal to itself.", "a=a"),
        ("Rule E2, symmetry. If a = b, then b = a.", null),
        ("Rule E3, transitivity. If a = b and b = c, then a = c.", null),
        ("Rule E4, substitution. If a = b, then b may replace a anywhere inside a larger term without changing what the term is equal to. In particular, if a = b then S(a) = S(b).", null),

        ("Part II. The Peano axioms, in Dedekind's second-order form. They describe the natural numbers using nothing but a first number 0 and a successor function S, which sends each number to the next.", null),
        ("Axiom P1. 0 is a natural number.", null),
        ("Axiom P2. If n is a natural number, so is S(n).", null),
        ("Axiom P3. 0 is not the successor of any natural number.", "S(a)≠0"),
        ("Axiom P4. S is one-to-one: if S(a) = S(b), then a = b. Different numbers have different successors.", null),
        ("Axiom P5, induction. If a property holds for 0, and holding for any n makes it hold for S(n), then it holds for every natural number.", null),
        ("Definition D1. The number 1 is the successor of 0.", "1=S(0)"),
        ("Definition D2. The number 2 is the successor of 1.", "2=S(1)"),
        ("Lemma L1. 1 and 2 are natural numbers. 0 is one by P1, so S(0), which is 1, is one by P2, and then S(1), which is 2, is one by P2 again.", null),

        ("Part III. Defining addition. In this form of the axioms addition is not assumed. It is defined by two equations, one saying how to add 0 and one saying how to add a successor, and a theorem shows that they pin down exactly one operation.", null),
        ("Axiom A1. Adding 0 changes nothing: for every a, a plus 0 is a.", "a+0=a"),
        ("Axiom A2. Adding a successor gives the successor of the sum: for all a and b, a plus S(b) is S(a plus b).", "a+S(b)=S(a+b)"),
        ("Theorem R, Dedekind's recursion theorem. For each natural number a there is exactly one function on the natural numbers that sends 0 to a and sends S(b) to the successor of its value at b. Calling that function's value at b the sum a + b makes A1 and A2 true, and no other choice does.", null),
        ("Proof of existence. Let G be the smallest set of pairs that contains (0, a) and that contains (S(b), S(y)) whenever it contains (b, y). Induction on b (P5) shows that each b has exactly one partner y in G. For b = 0: a second partner (0, y) could be removed from G without breaking either requirement, because by P3 no pair (S(b), S(y)) has 0 in front, and that contradicts G being smallest. For S(b), assuming b has the single partner y: a second pair (S(b), z) with z ≠ S(y) could be removed the same way, because by P4 the only pair that demands a partner for S(b) is the one built from (b, y).", null),
        ("Proof of uniqueness. If two functions both satisfy A1 and A2, they agree at 0 because both give a there, and if they agree at b they agree at S(b), because both give the successor of that common value. By P5 they agree everywhere.", null),

        ("Part IV. The first proof. Each line cites the rule, axiom or definition that licenses it, and the lines are then joined into one equation.", null),
        ("Step 1. D1 says 1 = S(0), so Rule E4 replaces the second 1 in 1 + 1 by S(0).", "1+1=1+S(0)"),
        ("Step 2. Axiom A2 with a = 1 and b = 0.", "1+S(0)=S(1+0)"),
        ("Step 3. Axiom A1 with a = 1.", "1+0=1"),
        ("Step 4. Rule E4 applies S to both sides of Step 3.", "S(1+0)=S(1)"),
        ("Step 5. D2 says 2 = S(1), and Rule E2 turns it around.", "S(1)=2"),
        ("Step 6. Rule E3 joins Step 1 and Step 2.", "1+1=S(1+0)"),
        ("Step 7. Rule E3 joins Step 6 and Step 4.", "1+1=S(1)"),
        ("Step 8. Rule E3 joins Step 7 and Step 5. This completes the first proof.", "1+1=2"),

        ("Part V. The answer is not a smaller number in disguise. Proving 1 + 1 = 2 would mean little if 2 turned out to equal 1 or 0, so both are ruled out from the axioms.", null),
        ("Step 9. 2 is not 0, because 2 = S(1) by D2 and P3 says no successor is 0.", "2≠0"),
        ("Step 10. 1 is not 0, because 1 = S(0) by D1 and P3 applies again.", "1≠0"),
        ("Step 11. 2 is not 1. If S(1) were equal to S(0), P4 would give 1 = 0, which Step 10 rules out. So S(1) ≠ S(0), and by D1 and D2 that says 2 ≠ 1.", "2≠1"),
        ("Step 12. By Step 8 the sum 1 + 1 is 2, so by Steps 9 and 11 it is neither 1 nor 0.", "1+1≠1"),

        ("Part VI. The second proof, from set theory. Here every number is a particular set, and adding means counting the elements of a union.", null),
        ("Axiom Z1, extensionality. Two sets are equal exactly when they have the same elements.", null),
        ("Definition D3, von Neumann numbers. 0 is the empty set ∅, and the successor of a set n is n ∪ {n}. So 1 = ∅ ∪ {∅} = {∅}, and 2 = {∅} ∪ {{∅}} = {∅, {∅}}.", null),
        ("Lemma L2. ∅ ≠ {∅}. The set {∅} has ∅ as an element and ∅ has no elements at all, so by Z1 they are different sets. In von Neumann's terms this is 0 ≠ 1 again, now proved inside set theory.", null),
        ("Definition D4, Kuratowski pairs. The ordered pair (x, y) is the set {{x}, {x, y}}.", null),
        ("Lemma L3. If (x, y) = (u, v), then x = u and y = v. The two elements of (x, y) are {x} and {x, y}, and their common part is {x}, so the pair determines x, and Z1 gives x = u. If x = y, the pair is {{x}}, so (u, v) has a single element, {u} = {u, v}, and v = u = x = y. Otherwise {x, y} is the only element with two members, on both sides, so {x, y} = {u, v}, and since x = u and x ≠ y this leaves y = v.", null),
        ("Definition D5, counting. A set X has n elements when there is a bijection from X onto the von Neumann number n: a function that pairs every element of X with exactly one element of n and uses every element of n exactly once.", null),
        ("Lemma L4, the pigeonhole principle. No set has two different numbers of elements. Composing bijections, it would follow that a number m is in bijection with a different number n, and of two different von Neumann numbers one is a proper part of the other. Induction on n shows that no von Neumann number is in bijection with a proper part of itself.", null),
        ("Definition D6, addition by counting. If A has m elements, B has n elements and A and B share no element, then m + n is the number of elements of A ∪ B.", null),
        ("Lemma L5, the choice of sets does not matter. Let A, B and A′, B′ both be pairs of disjoint sets with m and n elements, and take bijections f from A onto A′ and g from B onto B′. Using f on A and g on B handles every element of A ∪ B exactly once, because A and B share nothing, and it never sends two elements to the same place, because A′ and B′ share nothing. So A ∪ B and A′ ∪ B′ are in bijection and have the same number of elements. Together with Lemma L4 this makes D6 a definition of one number.", null),
        ("Step 13. Let A = {(∅, 0)} and B = {(∅, 1)}, using 0 = ∅ and 1 = {∅}. Each has exactly one element, and sending that element to ∅ is a bijection onto {∅}, so by D5 each has 1 element.", null),
        ("Step 14. A and B share no element. Their elements could only be equal if (∅, 0) = (∅, 1), which by Lemma L3 would need 0 = 1, and Lemma L2 says 0 ≠ 1.", null),
        ("Step 15. A ∪ B = {(∅, 0), (∅, 1)}. Define h by sending (∅, 0) to ∅ and (∅, 1) to {∅}.", null),
        ("Step 16. h is a bijection onto 2 = {∅, {∅}}. It is a function because its two inputs differ (Step 14), it uses both elements of 2, and it never sends both inputs to the same place because ∅ ≠ {∅} (Lemma L2).", null),
        ("Step 17. By D5 the union A ∪ B has 2 elements, so by D6 and Lemma L5 the sum 1 + 1 is 2. This completes the second proof.", "1+1=2"),

        ("Part VII. Both proofs are about the same addition. Part III defined addition by A1 and A2, and Part VI defined it by counting. The von Neumann numbers satisfy P1 to P5 with S(n) = n ∪ {n}, so if counting also satisfies A1 and A2, Theorem R says the two additions are one and the same.", null),
        ("Lemma L6, adding one new element. If a set B has n elements and z is not in B, then B ∪ {z} has S(n) elements. Extend a bijection from B onto n by sending z to n itself. That is the one element n ∪ {n} has and n lacks, since induction shows no von Neumann number is an element of itself.", null),
        ("Step 18. Counting satisfies A1. ∅ has 0 elements and shares nothing with any set A, and A ∪ ∅ = A, so m + 0 = m.", "a+0=a"),
        ("Step 19. Counting satisfies A2. Let A and B be disjoint with m and n elements, and pick z in neither. By Lemma L6, B ∪ {z} has S(n) elements, so m + S(n) counts A ∪ B ∪ {z}. The same set is (A ∪ B) ∪ {z}, and A ∪ B has m + n elements, so by Lemma L6 it has S(m + n) elements.", "a+S(b)=S(a+b)"),
        ("Step 20. Counting and the addition of Part III both satisfy A1 and A2, and Theorem R allows only one such operation, so the first two proofs prove the same fact.", null),

        ("Part VIII. The third proof, as Whitehead and Russell gave it in Principia Mathematica (1910–1913). There a number is not one chosen set but the class of all classes of that size, and every class is drawn from a single logical type, so no class is ever asked to contain itself.", null),
        ("Definition D7. 1 is the class of all classes with exactly one member: α belongs to 1 when, for some x, α has x as a member and nothing else.", null),
        ("Definition D8. 2 is the class of all classes with exactly two members: α belongs to 2 when, for some x and y with x ≠ y, α has x and y as members and nothing else.", null),
        ("Definition D9. The sum of two numbers μ and ν is the class of all unions α ∪ β in which α belongs to μ, β belongs to ν, and α and β have no member in common. Principia's own definition first replaces α and β by disjoint copies built from ordered pairs, so that disjoint representatives always exist; this simpler form is the one ∗54·43 speaks to.", null),
        ("Step 21. Proposition ∗54·43 of the first volume. If α and β both belong to 1, then α and β have no member in common exactly when α ∪ β belongs to 2.", null),
        ("Step 22. Proof of ∗54·43. Write α = {x} and β = {y}. They share a member exactly when x = y. Their union is {x, y}, which has exactly two members exactly when x ≠ y. The two conditions are the same.", null),
        ("Step 23. By D9, 1 + 1 is the class of all unions α ∪ β with α and β in 1 and sharing no member, and by ∗54·43 every such union is in 2. In the other direction, every member of 2 is {x, y} with x ≠ y, which is {x} ∪ {y}, a union of two members of 1 that share nothing. So 1 + 1 and 2 have exactly the same members.", null),
        ("Step 24. By extensionality for classes, 1 + 1 and 2 are the same class. This holds even in a type with fewer than two objects, where both classes are empty. This completes the third proof.", "1+1=2"),
        ("Principia presents ∗54·43 as the fact from which 1 + 1 = 2 will follow once arithmetical addition is defined. That definition takes most of another volume, and the arithmetic statement finally appears as ∗110·643 in the second volume, followed by the remark \"The above proposition is occasionally useful.\"", null)
    ];

    /// <summary>True when the text is exactly 1 + 1, in any spacing.</summary>
    public static bool Matches(string? text) => text is not null && string.Concat(text.Where(static c => !char.IsWhiteSpace(c))) == "1+1";

    /// <summary>The captions and formulas of the proof. A formula that fails to parse is a defect in the proof text, so it throws instead of silently dropping the line's mathematics.</summary>
    public static IReadOnlyList<(string Caption, ExpressionNode? Expression)> Steps() =>
        [.. Proof.Select(static step => (step.Caption, step.Source is null ? null : new MathExpressionParser().Parse(step.Source).Expression
            ?? throw new InvalidOperationException("The proof formula " + step.Source + " does not parse.")))];

    public static SolveDisplay Display()
    {
        var given = new MathExpressionParser().Parse("1+1").Expression!;
        var lines = Steps().Select(static step => new SolveDisplayLine(step.Caption, step.Expression)).ToList();
        return new SolveDisplay("Proof that 1 + 1 = 2", given, lines, [new BinaryExpression("=", given, LiteralExpression.Integer(2))], [], []);
    }
}
