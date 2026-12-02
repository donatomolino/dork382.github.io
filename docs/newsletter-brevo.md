# Newsletter — Brevo setup

The public site is static. Brevo hosts the forms, consent records, list management and sends. No secret belongs in the site or the Git repository.

## Provider setup (account owner)
1. Create a Free account at https://onboarding.brevo.com/ and verify account/sender identity. Use an authenticated address under donatomolino.it if available. Add only the DNS records Brevo requests in Cloudflare; preserve existing mail records.
2. Create two lists: Journal EN and Journal IT. Create one hosted signup form per list with email only, explicit consent and link to the applicable privacy notice. Enable double opt-in and an unsubscribe option. Disable unnecessary tracking if desired.
3. Save the two public HTTPS form URLs in src/config/newsletter.ts. Do not copy passwords or API keys into the repo. Both buttons remain hidden until their own URL is configured.
4. In Brevo Integrations, create RSS Campaign integration for each feed, if available in the Free account:
   - Journal EN: https://donatomolino.it/blog/en/rss.xml
   - Journal IT: https://donatomolino.it/blog/it/rss.xml
   - Use corresponding confirmed list, sender, localized subject, RSS item title, description and link.
   - Check daily, send automatically only when new posts appear. Start from the current published items to avoid historical mailouts; verify behavior in a test list first.
   - Use the built-in unsubscribe link and required sender identity/footer.
5. Verify the form from a test address, confirmation mail, subscriber language, one test message and unsubscribe. Confirm no historical posts are resent before enabling live campaigns.

The free plan currently advertises 300 total sends/day (including confirmation messages), not 300 per language. Do not enable a paid upgrade without approval. The RSS feature must be confirmed inside the account. If unavailable, an API-based GitHub Actions workflow can be added after account access is established; do not activate any sender before a live test. 

References:
- https://help.brevo.com/hc/en-us/articles/208589409-About-Brevo-s-pricing-plans
- https://help.brevo.com/hc/en-us/articles/208771869-Create-a-sign-up-form-in-Brevo
- https://help.brevo.com/hc/en-us/articles/360013130059-RSS-Campaign-integration-Automatically-share-your-blog-posts-with-your-subscribers
